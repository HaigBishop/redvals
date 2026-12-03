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
    #  - With X, A and B at zero distance from Y, Y's mean distance is (2 * 0 + 1) / 3 = 1/3, so Y is 1 / (1 + 1/3) = 3/4, and X (d = u = 0) takes Y's RED value
    @pytest.mark.parametrize("bac_newick, y_red_value, x_red_value", [
        (SMALL_BAC_NEWICK, 6 / 13, 25 / 39),
        ("(((A:1,B:3)X:1,C:1,E:4)Y:2,D:1)R;", 8 / 19, 35 / 57),
        ("(((A:0,B:0)X:0,C:1)Y:1,D:1)R;", 3 / 4, 3 / 4),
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

    def test_missing_branch_length_raises(self, tmp_path):
        """Test that a missing branch length raises an error and leaves both trees undecorated"""
        red_trees = make_small_red_trees(tmp_path, bac_newick="(((A,B:3)X:1,C:1)Y:2,D:1)R;")
        with pytest.raises(ValueError, match="no branch length"):
            red_trees.decorate_from_calc(progress_bar=False)
        # The archaeal tree is calculated first, but is not decorated either
        assert not any(hasattr(node, "red_value") for node in red_trees.get_nodes())
        assert not red_trees.is_decorated()


class TestDecorateFromTsv:
    @pytest.fixture
    def red_trees_and_tsv_paths(self, tmp_path):
        """Make the small RedTree and write TSVs for it, with no row for X (the MRCA of A and B)"""
        bac_tsv_path = tmp_path / "bac.tsv"
        arc_tsv_path = tmp_path / "arc.tsv"
        bac_tsv_path.write_text("A\t1.0\nB\t1.0\nC\t1.0\nD\t1.0\nA|D\t0.0\nA|C\t0.5\n")
        arc_tsv_path.write_text("H\t1.0\nI\t1.0\nH|I\t0.0\n")
        return make_small_red_trees(tmp_path), str(bac_tsv_path), str(arc_tsv_path)

    def test_missing_red_value_raises(self, red_trees_and_tsv_paths):
        """Test that a node with no RED value in the TSV raises an error and leaves both trees undecorated"""
        red_trees, bac_tsv_path, arc_tsv_path = red_trees_and_tsv_paths
        with pytest.raises(ValueError, match="fill_missing_red"):
            red_trees.decorate_from_tsv(bac_tsv_path, arc_tsv_path, progress_bar=False)
        # The archaeal TSV is complete and read first, but no node in either tree is decorated
        assert not any(hasattr(node, "red_value") for node in red_trees.get_nodes())
        assert not red_trees.is_decorated()

    def test_calc_after_failed_tsv(self, red_trees_and_tsv_paths):
        """Test that decorate_from_calc() on the same RedTree after a failed decorate_from_tsv() gives the calculated RED values only"""
        red_trees, bac_tsv_path, arc_tsv_path = red_trees_and_tsv_paths
        with pytest.raises(ValueError):
            red_trees.decorate_from_tsv(bac_tsv_path, arc_tsv_path, progress_bar=False)
        red_trees.decorate_from_calc(progress_bar=False)
        # Y has the calculated value (see TestDecorateFromCalc), not the TSV's 0.5
        assert red_trees.bac_tree.find_any(name="Y").red_value == pytest.approx(6 / 13)
        assert red_trees.bac_tree.find_any(name="X").red_value == pytest.approx(25 / 39)

    @pytest.mark.parametrize("y_rows, kept_red_value", [
        ("A|C\t0.5\nB|C\t0.6\n", 0.5),
        ("B|C\t0.6\nA|C\t0.5\n", 0.6),
    ])
    def test_conflicting_red_values_keep_first(self, tmp_path, y_rows, kept_red_value):
        """Test that when two rows give one node (Y, the MRCA of A|C and of B|C) different RED values, the first row is kept"""
        red_trees = make_small_red_trees(tmp_path)
        bac_tsv_path = tmp_path / "bac.tsv"
        arc_tsv_path = tmp_path / "arc.tsv"
        bac_tsv_path.write_text("A\t1.0\nB\t1.0\nC\t1.0\nD\t1.0\nA|D\t0.0\nA|B\t0.7\n" + y_rows)
        arc_tsv_path.write_text("H\t1.0\nI\t1.0\nH|I\t0.0\n")
        red_trees.decorate_from_tsv(str(bac_tsv_path), str(arc_tsv_path), progress_bar=False)
        assert red_trees.bac_tree.find_any(name="Y").red_value == kept_red_value

    def test_fill_missing_red_out_of_range_raises(self, red_trees_and_tsv_paths):
        """Test that a fill value that is not a RED value raises an error"""
        red_trees, bac_tsv_path, arc_tsv_path = red_trees_and_tsv_paths
        with pytest.raises(ValueError, match="between 0 and 1"):
            red_trees.decorate_from_tsv(bac_tsv_path, arc_tsv_path, progress_bar=False, fill_missing_red=1.5)

    def test_fill_missing_red(self, red_trees_and_tsv_paths):
        """Test that fill_missing_red gives its RED value to the nodes missing from the TSV, and only to them"""
        red_trees, bac_tsv_path, arc_tsv_path = red_trees_and_tsv_paths
        red_trees.decorate_from_tsv(bac_tsv_path, arc_tsv_path, progress_bar=False, fill_missing_red=0.8)
        assert red_trees.is_decorated()
        assert red_trees.bac_tree.find_any(name="X").red_value == 0.8
        assert red_trees.bac_tree.find_any(name="X").red_distance == pytest.approx(0.4)
        assert red_trees.bac_tree.find_any(name="Y").red_value == 0.5
