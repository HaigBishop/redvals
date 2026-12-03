"""
test_all: A script for testing the redvals module

Copyright (c) 2025 Haig Bishop

MIT License (see LICENSE file for details)
"""

import pytest
import os
import sys

# Add the parent directory to the path so we can import redvals.py
REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(REPO_DIR)
from redvals import RedTree, NodeInfo

# Sample paths for testing
BAC_TREE_PATH = os.path.join(REPO_DIR, "trees", "bac120_r220.tree")
ARC_TREE_PATH = os.path.join(REPO_DIR, "trees", "ar53_r220.tree")
BAC_DECORATED_TREE_PATH = os.path.join(REPO_DIR, "decorated_trees", "bac120_r220_decorated.pkl")
ARC_DECORATED_TREE_PATH = os.path.join(REPO_DIR, "decorated_trees", "ar53_r220_decorated.pkl")

# Small trees for testing, with leaves A to D in the bacterial tree and H and I in the archaeal tree
SMALL_BAC_NEWICK = "(((A:1,B:3)X:1,C:1)Y:2,D:1)R;"
SMALL_ARC_NEWICK = "(H:1,I:1)R;"


def make_small_red_trees(directory, bac_newick=SMALL_BAC_NEWICK, arc_newick=SMALL_ARC_NEWICK):
    """Write two Newick strings to .tree files in directory and load them as a RedTree"""
    bac_tree_path = directory / "bac.tree"
    arc_tree_path = directory / "arc.tree"
    bac_tree_path.write_text(bac_newick)
    arc_tree_path.write_text(arc_newick)
    return RedTree(str(bac_tree_path), str(arc_tree_path))


class TestRedTree:
    @pytest.fixture
    def skip_if_files_not_exist(self):
        """Skip tests if required tree files don't exist"""
        if not os.path.exists(BAC_TREE_PATH) or not os.path.exists(ARC_TREE_PATH):
            pytest.skip("Tree files not found for testing")
    
    @pytest.fixture
    def skip_if_decorated_files_not_exist(self):
        """Skip tests if decorated tree files don't exist"""
        if not os.path.exists(BAC_DECORATED_TREE_PATH) or not os.path.exists(ARC_DECORATED_TREE_PATH):
            pytest.skip("Decorated tree files not found for testing")
    
    def test_init_from_tree_files(self, skip_if_files_not_exist):
        """Test initialization from tree files"""
        red_trees = RedTree(BAC_TREE_PATH, ARC_TREE_PATH)
        assert red_trees is not None
        assert hasattr(red_trees, 'bac_tree')
        assert hasattr(red_trees, 'arc_tree')
        assert not red_trees.is_decorated()
    
    def test_init_from_decorated_trees(self, skip_if_decorated_files_not_exist):
        """Test initialization from decorated tree files"""
        red_trees = RedTree(BAC_DECORATED_TREE_PATH, ARC_DECORATED_TREE_PATH)
        assert red_trees is not None
        assert hasattr(red_trees, 'bac_tree')
        assert hasattr(red_trees, 'arc_tree')
        assert red_trees.is_decorated()
    
    def test_node_info(self, skip_if_decorated_files_not_exist):
        """Test node info retrieval"""
        red_trees = RedTree(BAC_DECORATED_TREE_PATH, ARC_DECORATED_TREE_PATH)
        # Test with a bacterial node ID (testing with a known leaf node ID)
        node_info = red_trees.get_node_info("bac00000001")
        assert isinstance(node_info, NodeInfo)
        assert node_info.domain == "bac"
        assert node_info.is_terminal == True
        assert 0 <= node_info.red_value <= 1
    
    def test_get_node(self, skip_if_decorated_files_not_exist):
        """Test node retrieval"""
        red_trees = RedTree(BAC_DECORATED_TREE_PATH, ARC_DECORATED_TREE_PATH)
        node = red_trees.get_node("bac00000001")
        assert hasattr(node, 'redvals_id')
        assert node.redvals_id == "bac00000001"
    
    def test_dist_between_nodes(self, skip_if_decorated_files_not_exist):
        """Test distance calculation between nodes"""
        red_trees = RedTree(BAC_DECORATED_TREE_PATH, ARC_DECORATED_TREE_PATH)
        # Test distance between two bacterial nodes
        distance, mrca_id = red_trees.dist_between_nodes("bac00000001", "bac00000002")
        assert isinstance(distance, float)
        assert isinstance(mrca_id, str)
        assert distance >= 0
        assert mrca_id.startswith("bac")
        
        # Test with invalid input
        with pytest.raises(ValueError):
            # Nodes from different domains should raise an error
            red_trees.dist_between_nodes("bac00000001", "arc00000001")

    def test_decorate_from_calc_matches_decorated_trees(self, skip_if_files_not_exist, skip_if_decorated_files_not_exist):
        """Test that calculating RED values reproduces the decorated trees"""
        red_trees = RedTree(BAC_TREE_PATH, ARC_TREE_PATH)
        red_trees.decorate_from_calc(progress_bar=False)
        decorated_red_trees = RedTree(BAC_DECORATED_TREE_PATH, ARC_DECORATED_TREE_PATH)
        # Compare the RED value of every node in both trees
        calculated_red_values = {node.redvals_id: node.red_value for node in red_trees.get_nodes()}
        decorated_red_values = {node.redvals_id: node.red_value for node in decorated_red_trees.get_nodes()}
        assert calculated_red_values == pytest.approx(decorated_red_values)


class TestNodeInfo:
    def test_node_info_creation(self):
        """Test NodeInfo class creation and attributes"""
        node_info = NodeInfo(
            domain="bac",
            red_value=0.95,
            gtdb_id="GB_GCA_123456789.1",
            redvals_id="bac00012345",
            is_terminal=True
        )
        
        assert node_info.domain == "bac"
        assert node_info.red_value == 0.95
        assert node_info.gtdb_id == "GB_GCA_123456789.1"
        assert node_info.redvals_id == "bac00012345"
        assert node_info.is_terminal == True
        assert node_info.red_distance == pytest.approx(0.1)


class TestDecorateFromCalc:
    # Worked by hand. X's mean distance to its leaves is (1 + 3) / 2 = 2, so from Y through X to A or B is 1 + 2 = 3 on average.
    #  - With two children, Y's mean distance is (2 * 3 + 1) / 3 = 7/3, so Y is 2 / (2 + 7/3) = 6/13 and X is 6/13 + 1 / (1 + 2) * (1 - 6/13) = 25/39
    #  - With a third child E, Y's mean distance is (2 * 3 + 1 + 4) / 4 = 11/4, so Y is 2 / (2 + 11/4) = 8/19 and X is 8/19 + 1 / (1 + 2) * (1 - 8/19) = 35/57
    @pytest.mark.parametrize("bac_newick, y_red_value, x_red_value", [
        (SMALL_BAC_NEWICK, 6 / 13, 25 / 39),
        ("(((A:1,B:3)X:1,C:1,E:4)Y:2,D:1)R;", 8 / 19, 35 / 57),
    ])
    def test_hand_worked_trees(self, tmp_path, bac_newick, y_red_value, x_red_value):
        """Test calculated RED values against small trees worked by hand"""
        red_trees = make_small_red_trees(tmp_path, bac_newick=bac_newick)
        red_trees.decorate_from_calc(progress_bar=False)
        bac_tree = red_trees.bac_tree
        # The root is 0 and the leaves are 1
        assert bac_tree.root.red_value == 0.0
        assert all(leaf.red_value == 1.0 for leaf in bac_tree.get_terminals())
        # The internal nodes match the hand calculation
        assert bac_tree.find_any(name="Y").red_value == pytest.approx(y_red_value)
        assert bac_tree.find_any(name="X").red_value == pytest.approx(x_red_value)
        assert bac_tree.find_any(name="X").red_distance == pytest.approx(2 * (1 - x_red_value))
