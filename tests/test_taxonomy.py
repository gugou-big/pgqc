"""Tests for the taxonomy reader.

The ``.dmp`` fixtures follow the NCBI layout (pipe-separated, space padded), so
the parsing is checked against the real format rather than a convenience shape.

The fixture tree is built so that **every** distance category in QC2's threshold
table is reachable between two species: the whole ladder is exercised, because
the threshold table assigns a different gate to each rung and a wrong mapping
would silently apply the wrong threshold.
"""

import pytest

from pgqc.taxonomy import (DISTANCE_ORDER, RANK_ORDER, RANK_TO_CATEGORY,
                           TaxonNode, Taxonomy, TaxonomyError)

# ── fixture tree ────────────────────────────────────────────────────────────
#   1  root                          (no rank)
#   2  Bacteria                      (superkingdom)
#   3  Eukaryota                     (superkingdom)
#  10  Metazoa                       (kingdom)        under 3
#   9  Chordata                      (phylum)         under 10
#   8  Mammalia                      (class)          under 9
#   4  Primates                      (order)          under 8
#   5  Hominidae                     (family)         under 4
#   6  Homo                          (genus)          under 5
#   7  Homo sapiens                  (species)        under 6   = taxid 9606
#  38  Callitrichidae                (family)         under 4   -> same order, other family
#  39  Callithrix                    (genus)          under 38
#  40  Callithrix jacchus            (species)        under 39
#  34  Rodentia                      (order)          under 8   -> same class, other order
#  35  Muridae                       (family)         under 34
#  36  Mus                           (genus)          under 35
#  37  Mus musculus                  (species)        under 36  = taxid 10090
#  31  Actinopterygii                (class)          under 9   -> same phylum, other class
#  32  Danio                         (genus)          under 31
#  33  Danio rerio                   (species)        under 32  = taxid 7955
#  12  Arthropoda                    (phylum)         under 10  -> same kingdom, other phylum
#  11  Insecta                       (class)          under 12
#  13  Diptera                       (order)          under 11
#  14  Drosophilidae                 (family)         under 13
#  15  Drosophila                    (genus)          under 14
#  16  Drosophila melanogaster       (species)        under 15  = taxid 7227
#  30  Pan                           (genus)          under 5   -> same family, other genus
#  41  Pan troglodytes               (species)        under 30  = taxid 9598
#  20  Pseudomonadota                (phylum)         under 2
#  21  Gammaproteobacteria           (class)          under 20
#  22  Enterobacterales              (order)          under 21
#  23  Enterobacteriaceae            (family)         under 22
#  24  Escherichia                   (genus)          under 23
#  25  Escherichia coli              (species)        under 24  = taxid 562
#  50  Fungi                        (kingdom)        under 3   -> same superkingdom, other kingdom
#  51  Saccharomyces                 (genus)          under 50
#  52  Saccharomyces cerevisiae      (species)        under 51  = taxid 4932
NODES = """\
1 | 1 | no rank |
2 | 1 | superkingdom |
3 | 1 | superkingdom |
10 | 3 | kingdom |
9 | 10 | phylum |
8 | 9 | class |
4 | 8 | order |
5 | 4 | family |
6 | 5 | genus |
7 | 6 | species |
38 | 4 | family |
39 | 38 | genus |
40 | 39 | species |
34 | 8 | order |
35 | 34 | family |
36 | 35 | genus |
37 | 36 | species |
31 | 9 | class |
32 | 31 | genus |
33 | 32 | species |
12 | 10 | phylum |
11 | 12 | class |
13 | 11 | order |
14 | 13 | family |
15 | 14 | genus |
16 | 15 | species |
30 | 5 | genus |
41 | 30 | species |
50 | 3 | kingdom |
51 | 50 | genus |
52 | 51 | species |
20 | 2 | phylum |
21 | 20 | class |
22 | 21 | order |
23 | 22 | family |
24 | 23 | genus |
25 | 24 | species |
"""

NAMES = """\
1 | root | | scientific name |
2 | Bacteria | | scientific name |
2 | bacteria | | synonym |
3 | Eukaryota | | scientific name |
10 | Metazoa | | scientific name |
9 | Chordata | | scientific name |
8 | Mammalia | | scientific name |
4 | Primates | | scientific name |
5 | Hominidae | | scientific name |
6 | Homo | | scientific name |
7 | Homo sapiens | | scientific name |
7 | human | | common name |
38 | Callitrichidae | | scientific name |
39 | Callithrix | | scientific name |
40 | Callithrix jacchus | | scientific name |
34 | Rodentia | | scientific name |
35 | Muridae | | scientific name |
36 | Mus | | scientific name |
37 | Mus musculus | | scientific name |
31 | Actinopterygii | | scientific name |
32 | Danio | | scientific name |
33 | Danio rerio | | scientific name |
12 | Arthropoda | | scientific name |
11 | Insecta | | scientific name |
13 | Diptera | | scientific name |
14 | Drosophilidae | | scientific name |
15 | Drosophila | | scientific name |
16 | Drosophila melanogaster | | scientific name |
30 | Pan | | scientific name |
41 | Pan troglodytes | | scientific name |
20 | Pseudomonadota | | scientific name |
21 | Gammaproteobacteria | | scientific name |
22 | Enterobacterales | | scientific name |
23 | Enterobacteriaceae | | scientific name |
24 | Escherichia | | scientific name |
25 | Escherichia coli | | scientific name |
50 | Fungi | | scientific name |
51 | Saccharomyces | | scientific name |
52 | Saccharomyces cerevisiae | | scientific name |
"""

HUMAN = 7
FLY = 16
ECOLI = 25
YEAST = 52
MOUSE = 37
ZEBRAFISH = 33
CHIMP = 41
MARMOSET = 40
HUMAN_GENUS = 6

N_NODES = 37


@pytest.fixture
def taxdump(tmp_path):
    (tmp_path / "nodes.dmp").write_text(NODES, encoding="utf-8")
    (tmp_path / "names.dmp").write_text(NAMES, encoding="utf-8")
    return str(tmp_path)


# ── loading ─────────────────────────────────────────────────────────────────

def test_missing_taxdump_reports_the_missing_files(tmp_path):
    t = Taxonomy(str(tmp_path))
    assert set(t.check_files()) == {"nodes.dmp", "names.dmp"}
    with pytest.raises(TaxonomyError, match="missing"):
        t.ensure(HUMAN)


def test_ensure_loads_the_whole_lineage(taxdump):
    t = Taxonomy(taxdump)
    assert t.ensure(HUMAN)
    for ancestor in (6, 5, 4, 8, 9, 10, 3, 1):
        assert ancestor in t.nodes, f"ancestor {ancestor} not loaded"


def test_ensure_does_not_load_unrelated_branches(taxdump):
    t = Taxonomy(taxdump)
    t.ensure(HUMAN)
    # The bacterial branch shares only the root, so nothing below it is needed.
    assert ECOLI not in t.nodes
    assert 24 not in t.nodes


def test_ensure_follows_parents_that_appear_before_the_child(taxdump):
    """A single pass cannot walk the chain: parents often precede children.

    In this fixture taxid 10 (Metazoa) is declared before 9 (Chordata) which
    points at it, and 3 (Eukaryota) before both.  Resolving 7 must still reach
    the root.
    """
    t = Taxonomy(taxdump)
    assert t.ensure(HUMAN)
    assert [n.taxid for n in t.lineage(HUMAN)][-1] == 1


def test_unknown_taxid_returns_false(taxdump):
    t = Taxonomy(taxdump)
    assert not t.ensure(999999)
    assert t.name(999999) is None
    assert t.lineage(999999) == []
    assert t.rank(999999) is None


def test_load_all_reads_every_node(taxdump):
    t = Taxonomy(taxdump).load_all()
    assert len(t.nodes) == N_NODES


def test_a_dangling_parent_does_not_loop_forever(taxdump):
    # taxid 50 points at a parent that does not exist in nodes.dmp.
    text = NODES + "60 | 999 | species |\n"
    import os
    with open(os.path.join(taxdump, "nodes.dmp"), "w", encoding="utf-8") as fh:
        fh.write(text)
    t = Taxonomy(taxdump)
    assert t.ensure(60)
    assert [n.taxid for n in t.lineage(60)] == [60]


# ── names and ranks ─────────────────────────────────────────────────────────

def test_scientific_name_is_used_not_synonyms(taxdump):
    t = Taxonomy(taxdump)
    assert t.name(HUMAN) == "Homo sapiens"       # not "human"


def test_direct_name_does_not_invalidate_later_lineage(taxdump):
    t = Taxonomy(taxdump)
    assert t.name(HUMAN) == "Homo sapiens"
    assert not t.nodes
    assert t.name(HUMAN) == "Homo sapiens"
    lineage = t.lineage(HUMAN)
    assert lineage[0].name == "Homo sapiens" and lineage[-1].name == "root"
    assert t.genus(HUMAN) == "Homo"
    assert t.distance(HUMAN, ECOLI) == "cross_domain"


def test_direct_name_rejects_orphan_and_malformed_node(tmp_path):
    (tmp_path / "nodes.dmp").write_text("1 | 1 | no rank |\n21 | bad | species |\n")
    (tmp_path / "names.dmp").write_text(
        "20 | Orphan | | scientific name |\n21 | Bad | | scientific name |\n")
    t = Taxonomy(str(tmp_path))
    assert t.name(20) is None and t.name(21) is None


def test_direct_name_ignores_prior_common_name(tmp_path):
    (tmp_path / "nodes.dmp").write_text("1|1|no rank|\n 7 | 1 | species |\n")
    (tmp_path / "names.dmp").write_text(
        "7 | human | | common name |\n7 | Homo sapiens | | scientific name |\n")
    assert Taxonomy(str(tmp_path)).name(7) == "Homo sapiens"


def test_rank_lookup(taxdump):
    t = Taxonomy(taxdump)
    assert t.rank(HUMAN) == "species"
    assert t.rank(HUMAN_GENUS) == "genus"
    assert t.rank(5) == "family"


def test_genus_and_rank_names(taxdump):
    t = Taxonomy(taxdump)
    assert t.genus(HUMAN) == "Homo"
    assert t.genus(FLY) == "Drosophila"
    assert t.name_at_rank(HUMAN, "superkingdom") == "Eukaryota"
    assert t.name_at_rank(HUMAN, "family") == "Hominidae"
    assert t.name_at_rank(ECOLI, "superkingdom") == "Bacteria"


def test_name_at_rank_is_none_when_the_rank_is_absent(taxdump):
    t = Taxonomy(taxdump)
    # The bacterial branch of the fixture has no kingdom node.
    assert t.name_at_rank(ECOLI, "kingdom") is None


def test_lineage_is_rooted_and_ordered(taxdump):
    t = Taxonomy(taxdump)
    ids = [n.taxid for n in t.lineage(HUMAN)]
    assert ids[0] == HUMAN                       # starts at the query
    assert ids[-1] == 1                          # ends at the root
    assert ids.index(HUMAN_GENUS) < ids.index(5) < ids.index(4) < ids.index(3)


def test_lineage_is_cached(taxdump):
    t = Taxonomy(taxdump)
    first = t.lineage(HUMAN)
    assert t.lineage(HUMAN) is first


def test_find_by_name(taxdump):
    t = Taxonomy(taxdump)
    assert t.find_by_name("Homo sapiens") == [HUMAN]
    assert t.find_by_name("homo sapiens") == [HUMAN]   # case-insensitive
    assert t.find_by_name("Not a species") == []


# ── distance: the whole ladder ──────────────────────────────────────────────

def test_same_taxid_is_same_species(taxdump):
    t = Taxonomy(taxdump)
    assert t.distance(HUMAN, HUMAN) == "same_species"


@pytest.mark.parametrize("a,b,expected,why", [
    (HUMAN, ECOLI, "cross_domain", "Eukaryota vs Bacteria"),
    (HUMAN, YEAST, "cross_kingdom", "Metazoa vs Fungi, both Eukaryota"),
    (HUMAN, FLY, "cross_phylum", "Chordata vs Arthropoda, both Metazoa"),
    (HUMAN, ZEBRAFISH, "cross_class", "Mammalia vs Actinopterygii, both Chordata"),
    (HUMAN, MOUSE, "cross_order", "Primates vs Rodentia, both Mammalia"),
    (HUMAN, MARMOSET, "within_order", "Hominidae vs Callitrichidae, both Primates"),
    (HUMAN, CHIMP, "within_family", "Homo vs Pan, both Hominidae"),
    (HUMAN, HUMAN_GENUS, "within_genus", "species vs its own genus: nothing differs"),
])
def test_distance_follows_the_first_differing_rank(taxdump, a, b, expected, why):
    t = Taxonomy(taxdump)
    assert t.distance(a, b) == expected, why


def test_every_category_except_same_species_is_reachable(taxdump):
    """Guards the ladder itself: a fixture change must not silently drop a rung."""
    t = Taxonomy(taxdump)
    seen = {t.distance(HUMAN, other)
            for other in (ECOLI, YEAST, FLY, ZEBRAFISH, MOUSE, MARMOSET, CHIMP,
                         HUMAN_GENUS)}
    seen.add("same_species")
    assert seen == set(DISTANCE_ORDER), f"unreachable: {set(DISTANCE_ORDER) - seen}"


def test_distance_is_symmetric(taxdump):
    t = Taxonomy(taxdump)
    for other in (ECOLI, YEAST, FLY, ZEBRAFISH, MOUSE, MARMOSET, CHIMP):
        assert t.distance(HUMAN, other) == t.distance(other, HUMAN)


def test_distance_is_cached(taxdump):
    t = Taxonomy(taxdump)
    t.distance(HUMAN, FLY)
    assert len(t._distance_cache) == 1
    t.distance(HUMAN, FLY)
    assert len(t._distance_cache) == 1


def test_a_rank_absent_on_one_side_is_skipped_not_guessed(taxdump):
    """The bacterial branch has no kingdom, so the first shared differing rank wins.

    Walking far -> near, superkingdom already differs, so the missing kingdom on
    the bacterial side never comes into play; but if superkingdom had matched,
    the absent kingdom must not be treated as a difference.
    """
    t = Taxonomy(taxdump)
    assert t.name_at_rank(ECOLI, "kingdom") is None
    assert t.distance(HUMAN, ECOLI) == "cross_domain"


def test_distance_categories_are_ordered_far_to_near():
    assert DISTANCE_ORDER[0] == "cross_domain"
    assert DISTANCE_ORDER[-1] == "same_species"
    assert len(DISTANCE_ORDER) == len(set(DISTANCE_ORDER))


def test_rank_to_category_covers_every_walked_rank():
    assert set(RANK_TO_CATEGORY) == set(RANK_ORDER)


def test_taxon_node_defaults():
    n = TaxonNode(taxid=1, parent_taxid=1, rank="no rank")
    assert n.name == ""
