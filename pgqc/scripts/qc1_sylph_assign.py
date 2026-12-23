#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""qc1_sylph_assign — turn sylph profile output into a QC1 species assignment.

QC1 v2 step 4 answers one question for every sample that failed containment:
**what species is the foreign sequence from?**  sylph profiles the sample's
FASTA against the GTDB / eukaryote / viral databases and reports one row per
genome with a sequence abundance and an ANI estimate.

Why a separate script instead of awk:
  * sylph columns are version-dependent (Taxonomic_abundance / Sequence_abundance
    only exist for `profile`, not `query`), so columns are located by header;
  * the databases are queried separately (different sketch c values), so one
    sample produces several TSVs that must be merged;
  * GTDB names carry GB_/RS_ prefixes and version suffixes, while the taxonomy
    files may not — matching needs normalisation;
  * the report is genus- and species-level, and archaea are dropped here rather
    than at build time (the prebuilt GTDB database cannot be trimmed).

Taxonomy file formats accepted
  GTDB   : <genome>\t<d__...;p__...;...;s__...>            (2 columns)
  RefSeq : Genome_file ... Taxonomy ...                    (header row)

Target species
  The user declares the species of the pangenome (a reference genome, or --target-species as a
  fallback name).  The question QC1 answers is then "is there a NON-target species in this
  sample", so hits on the target are removed before the roll-up:
      --target-species "Homo sapiens"     matched against the taxonomy lineage and the
                                          genome description, case-insensitive, spaces/underscores
                                          equivalent; a genus ("Homo") removes the whole genus.
      --target-taxa-from-ref <fasta>      alternative: names found in the FASTA headers.
  PGQC profiles the flagged haplotype FASTA. Abundances are conditional on
  each profile's retained references. Removing the target does not rescale
  other calls to 100% or estimate the fraction of foreign bases.

Output (one row per sample)
  sample  top_genus  genus_abund  top_species  species_abund
          second_species  second_abund  margin  source  n_hits  note  non_target
  non_target = yes when at least one non-target species passed --min-ani, else no.
  then, for every database that produced a profile (sorted by tag):
          <db>_genus_top1  <db>_genus_top1_abund  ... up to --top-k
  -- the top-k GENERA of that database ranked INSIDE it (abundances of different databases are not
     comparable).  <db>_top1/<db>_top2 keep the old species-level columns for compatibility.
  top_genus is the verdict: QC1 only asks whether the foreign sequence belongs to the right GENUS
  (--rank-level genus, the default).  The species columns are reference only.
  top_genus_ani / top_species_ani / second_species_ani hold the ANI of the chosen calls.

Ranking
-------
Abundance decides (it answers "how much of the sample is this taxon").  ANI only breaks near-ties:
when two taxa are within --ani-tiebreak percentage points of the top abundance (default 1.0), the
higher ANI wins.  ANI alone is not used as the sort key -- it measures similarity, not amount, and
saturates at 100 (on the 261206 profiles a 0.0148 % human trace at ANI 100 outranked 99.985 % yeast
at ANI 98.05).  --ani-tiebreak 0 restores the plain abundance order.

Uncultured / placeholder taxa
-----------------------------
GTDB names many lineages by an alphanumeric placeholder rather than a published genus:
G047199095, ECMA0423, UBA1234, sp047199055.  A placeholder is not a genus anyone can act on, and
it outranks the real genus surprisingly often: on the 261216 benchmark 23 flagged samples had a
placeholder as their top call, and for 9 of the 10 pure E. coli samples the top call was
G047199095 / G047199115 instead of Escherichia.

With --drop-uncultured (default ON), a recognised name at the start of the genome
description can resolve a placeholder. The note records these recoveries.
`n_placeholder` counts unresolved hits dropped from the ranking. The original
top call is kept in `raw_top_species`. Use
--keep-uncultured to restore the old behaviour.
"""

import argparse
import csv
import glob
import os
import re
import sys
from collections import defaultdict


#: GTDB placeholder GENUS names: an accession-like token rather than a published genus.
#: Seen in the 261216 benchmark: G047199095, G047199115, ECMA0423.  UBA\d+ and sp\d+ are the
#: other GTDB placeholder forms.
#:
#: Only the genus slot is tested.  A placeholder *species* under a real genus
#: ("Escherichia sp004211955") is kept: its genus is published and correct, and QC1 scores the
#: genus.  Dropping it would discard a correct genus call.
PLACEHOLDER_GENUS = re.compile(r"^(?:G\d{4,}|ECMA\d+|UBA\d+|sp\d{4,}|DRAFT_)", re.IGNORECASE)



# ── taxonomy ────────────────────────────────────────────────────────────

def _norm(name):
    """Normalise a genome identifier for cross-file matching."""
    n = os.path.basename(str(name).strip())
    for ext in ('.gz', '.fa', '.fasta', '.fna'):
        if n.lower().endswith(ext):
            n = n[:-len(ext)]
    n = n.replace('_genomic', '')
    return n


def _norm_loose(name):
    """Also drop GTDB GB_/RS_ prefixes and the trailing version."""
    n = _norm(name)
    for pre in ('GB_', 'RS_'):
        if n.startswith(pre):
            n = n[len(pre):]
    return n.split('.')[0]


def load_taxonomy(paths):
    """Return {genome_key: lineage_string} with both strict and loose keys.

    The lineage is simply the field that contains ';' — true for GTDB
    (genome<TAB>lineage) and for RefSeq taxonomy.tsv (Genome_file, Taxonomy, …)
    alike, so no per-format branching is needed.
    """
    tax = {}
    for path in paths:
        if not path or not os.path.exists(path):
            continue
        with open(path, encoding='utf-8', errors='ignore') as fh:
            for line in fh:
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 2:
                    continue
                genome = parts[0].strip()
                if genome in ('Genome_file', 'genome', 'accession'):
                    continue
                lineage = next((p.strip() for p in parts[1:] if ';' in p), None)
                if not lineage:
                    continue
                tax[_norm(genome)] = lineage
                tax.setdefault(_norm_loose(genome), lineage)
    return tax


def ranks(lineage):
    """Return (domain, genus, species) from either lineage dialect.

    GTDB    : d__Bacteria;p__…;g__Escherichia;s__Escherichia coli   (prefixed)
    RefSeq  : Eukaryota;Chordata;Mammalia;Primates;Hominidae;Homo;Homo sapiens
              (taxonkit {k};{p};{c};{o};{f};{g};{s} — no prefixes)
    For the positional dialect, genus/species are taken from the END, which is
    robust to whether the file includes superkingdom/phylum extras.
    """
    fields = [f.strip() for f in lineage.split(';') if f.strip()]
    if not fields:
        return '', '', ''
    if any(f.startswith(('d__', 'g__', 's__')) for f in fields):
        d = next((f[3:] for f in fields if f.startswith('d__')), '')
        g = next((f for f in fields if f.startswith('g__')), '')
        s = next((f for f in fields if f.startswith('s__')), '')
        return d, g, s
    d = fields[0]
    g = 'g__' + fields[-2] if len(fields) >= 2 else ''
    s = 's__' + fields[-1]
    return d, g, s


def domain_of(lineage):
    return ranks(lineage)[0]


# ── sylph profiles ──────────────────────────────────────────────────────

def read_profile(path, tag=''):
    """Yield dicts of the columns we use, located by header."""
    with open(path, encoding='utf-8', errors='ignore') as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        if not reader.fieldnames:
            return
        for row in reader:
            genome = row.get('Genome_file') or row.get('genome') or ''
            if not genome:
                continue
            abund = (row.get('Sequence_abundance')
                     or row.get('Taxonomic_abundance') or '0')
            try:
                abund = float(abund)
            except ValueError:
                abund = 0.0
            try:
                ani = float(row.get('Adjusted_ANI') or row.get('Naive_ANI') or 0)
            except ValueError:
                ani = 0.0
            yield {'genome': genome, 'abund': abund, 'ani': ani, 'source': tag,
                   'desc': row.get('Contig_name') or ''}


def norm_taxon(x):
    """Lower-case, underscores/semicolons as spaces, single-spaced."""
    return ' '.join(str(x).replace('_', ' ').replace(';', ' ').lower().split())


def _rank_names(lineage):
    """Taxon names of a lineage string, one per rank: 'g__Homo;s__Homo sapiens' -> ['homo', 'homo sapiens']."""
    out = []
    for part in str(lineage).split(';'):
        part = part.strip()
        name = part.split('__', 1)[1] if '__' in part else part
        name = norm_taxon(name)
        if name:
            out.append(name)
    return out


def is_target(record, lineage, target_names):
    """True when the hit is the declared species, or lies inside the declared genus/family/...

    A target name matches a whole RANK name of the lineage ('homo' = genus Homo, never 'homologous'),
    or, when the genome has no lineage, a whole-word phrase of the sylph contig description
    ('... Homo sapiens chromosome 1 ...').  Human endogenous viruses are NOT the target species:
    their lineage is a virus, they stay in the report unless excluded by the caller.
    """
    if not target_names:
        return False
    names = _rank_names(lineage)
    desc = ' ' + norm_taxon(record.get('desc', '')) + ' '
    for tn in target_names:
        n = norm_taxon(tn)
        if not n:
            continue
        if n in names:
            return True
        if not lineage and (' ' + n + ' ') in desc:
            return True
    return False


def is_placeholder(name):
    """True when a taxon name is a GTDB placeholder rather than a published name.

    ``G047199095``, ``ECMA0423``, ``UBA1234``, ``sp047199055`` and ``DRAFT_...`` are
    accession-like tokens, not genera.  The check is applied to the genus slot.
    """
    return bool(PLACEHOLDER_GENUS.match((name or '').strip()))


def description_taxonomy(desc, known_genera):
    """Recover a published genus/species from a RefSeq genome description.

    GTDB R232 assigns some RefSeq genomes to placeholder genera even though the
    genome FASTA header names a perfectly ordinary species (for example
    ``CP178306.1 Escherichia coli strain ECGI0523``).  Dropping such a hit
    leaves a pure E. coli sample unassigned.  For placeholder hits only, match
    the binomial at the start of the description against genera already seen
    as published names in the loaded taxonomy.  This is deliberately
    conservative: no free-text taxonomy invention and no mapping when the
    description has no recognised genus (``uncultured``, ``x``, ...).

    Returns ``(genus, species)``; species is empty unless a normal lowercase
    epithet follows the genus.
    """
    words = (desc or '').strip().split()
    if len(words) < 2 or not known_genera:
        return '', ''
    # The description normally starts with an accession (CP178306.1, NZ_...),
    # but some RefSeq entries start directly with the binomial.
    start = 1 if re.match(r'^[A-Za-z]{1,8}_?\d+(?:\.\d+)?$', words[0]) else 0
    if start + 1 >= len(words):
        return '', ''
    genus_word = words[start].strip('.,;:()[]')
    canonical = known_genera.get(genus_word.lower())
    if not canonical:
        return '', ''
    epithet = words[start + 1].strip('.,;:()[]')
    blocked = {'sp', 'spp', 'strain', 'isolate', 'chromosome', 'bacterium',
               'contig', 'clone', 'plasmid', 'group', 'genome', 'uncultured'}
    if re.fullmatch(r'[a-z][a-z-]{1,}', epithet) and epithet not in blocked:
        return canonical, canonical + ' ' + epithet
    return canonical, ''


def _pick_winner(items, tol):
    """Index of the winner among ``(name, abund, ani)`` items.

    Abundance answers the question the verdict asks: how much of the sample is
    this taxon.  ANI only breaks near-ties -- among taxa within ``tol``
    percentage points of the top abundance the higher ANI wins.  ANI alone is
    the wrong key: it measures similarity, not amount, and saturates at 100
    (a 0.01 % trace of a near-identical genome would outrank the taxon that
    makes up the sample).
    """
    if not items:
        return None
    if tol <= 0 or len(items) == 1:
        return max(range(len(items)), key=lambda i: items[i][1])
    top = max(it[1] for it in items)
    cand = [i for i, it in enumerate(items) if it[1] >= top - tol]
    return max(cand, key=lambda i: (items[i][2], items[i][1]))


def rank_with_tiebreak(items, tol, n=None):
    """Order ``(name, abund, ani)`` items: abundance first, ANI breaks near-ties.

    Repeatedly picks the winner of :func:`_pick_winner`; ``tol <= 0`` gives the
    plain abundance order.
    """
    pool = list(items)
    out = []
    while pool and (n is None or len(out) < n):
        i = _pick_winner(pool, tol)
        out.append(pool.pop(i))
    return out


def index_named_genera(tax):
    """Build once per taxonomy batch, independent of the sample or database."""
    known_genera = {}
    for lineage in dict.fromkeys(tax.values()):
        _, known_g, _ = ranks(lineage)
        known_g = clean(known_g) if known_g else ''
        if known_g and not is_placeholder(known_g):
            known_genera.setdefault(known_g.lower(), known_g)
    return known_genera


def summarise(records, tax, min_ani, exclude_domain, target_names=(),
              drop_uncultured=True, ani_tiebreak=1.0, known_genera=None):
    """Roll up to genus/species and return the summary tuple.

    Distinct reference genomes assigned to the same taxon are summed within a
    database.  This is needed when sylph splits one species across several
    representative genomes (for example, 53.2% and 46.8% across two *E. coli*
    references).  Abundances are NOT summed across databases because each
    sylph run normalises independently.  For a taxon seen in several databases
    the strongest within-database aggregate is retained.

    Returns ``(genus, genus_abund, genus_ani, species, species_abund,
    species_ani, second_species, second_abund, second_species_ani, note,
    n_hits, source, n_placeholder, raw_genus, raw_species)``.
    ``raw_*`` is the top call BEFORE placeholder removal, kept so the report can
    show what was dropped.  Ranking is by abundance; ``ani_tiebreak`` lets ANI
    decide between taxa within that many percentage points of the top abundance
    (0 disables it).
    """
    genus_evidence = {}     # taxon -> source -> genome -> (abundance, ANI)
    species_evidence = {}
    raw_genus_evidence = {}
    raw_species_evidence = {}
    n_hits = 0
    unknown = 0
    n_target = 0
    n_placeholder = 0
    n_description_mapped = 0
    if known_genera is None:
        known_genera = index_named_genera(tax)

    def keep(store, key, abund, ani, source, genome):
        if not key:
            return
        src = str(source or "")
        genome_key = _norm(genome) or _norm_loose(genome) or str(genome)
        genomes = store.setdefault(key, {}).setdefault(src, {})
        cur = genomes.get(genome_key)
        # A malformed/repeated profile row must not count one genome twice.
        if cur is None or abund > cur[0] or (abund == cur[0] and ani > cur[1]):
            genomes[genome_key] = (abund, ani)

    def finish(store):
        """Sum unique genome evidence within source, then select one source."""
        finished = {}
        for key, sources in store.items():
            for source, genomes in sources.items():
                abundance = sum(v[0] for v in genomes.values())
                weight = sum(max(v[0], 0.0) for v in genomes.values())
                ani = (sum(max(v[0], 0.0) * v[1] for v in genomes.values()) / weight
                       if weight else max((v[1] for v in genomes.values()), default=0.0))
                cur = finished.get(key)
                if (cur is None or abundance > cur[0]
                        or (abundance == cur[0] and ani > cur[1])):
                    finished[key] = (abundance, ani, source)
        return finished

    for r in records:
        if r['ani'] and r['ani'] < min_ani:
            continue
        lineage = (tax.get(_norm(r['genome']))
                   or tax.get(_norm_loose(r['genome'])) or '')
        if not lineage:
            unknown += 1
            continue
        if exclude_domain and domain_of(lineage) == exclude_domain:
            continue
        if is_target(r, lineage, target_names):
            n_target += 1
            continue
        _, g, s = ranks(lineage)
        g = g or 'g__Unclassified'
        s = s or 's__Unclassified'
        mapped_g, mapped_s = '', ''
        if drop_uncultured and is_placeholder(clean(g)):
            mapped_g, mapped_s = description_taxonomy(r.get('desc', ''), known_genera)
            if mapped_g and is_target(r, 'g__' + mapped_g + ';s__' + mapped_s, target_names):
                n_target += 1
                continue
        n_hits += 1
        keep(raw_genus_evidence, g, r['abund'], r['ani'], r['source'], r['genome'])
        keep(raw_species_evidence, s, r['abund'], r['ani'], r['source'], r['genome'])
        if drop_uncultured and is_placeholder(clean(g)):
            if not mapped_g:
                # Counted, not silently discarded: n_placeholder and raw_* keep them visible.
                n_placeholder += 1
                continue
            # A placeholder genus is still kept in raw_* above.  Its named
            # genus from the genome description is used only for the active
            # ranking, so the raw call remains auditable.
            g = 'g__' + mapped_g
            s = 's__' + mapped_s if mapped_s else ''
            n_description_mapped += 1
        keep(genus_evidence, g, r['abund'], r['ani'], r['source'], r['genome'])
        keep(species_evidence, s, r['abund'], r['ani'], r['source'], r['genome'])

    genus_best = finish(genus_evidence)
    species_best = finish(species_evidence)
    raw_genus_best = finish(raw_genus_evidence)
    raw_species_best = finish(raw_species_evidence)

    def top2(store):
        ranked = rank_with_tiebreak([(k, v[0], v[1]) for k, v in store.items()],
                                    ani_tiebreak)
        if not ranked:
            return ('', 0.0, 0.0, '', 0.0, 0.0, '')
        n1, a1, i1 = ranked[0]
        if len(ranked) > 1:
            n2, a2, i2 = ranked[1]
        else:
            n2, a2, i2 = '', 0.0, 0.0
        return (n1, a1, i1, n2, a2, i2, store[n1][2])

    g1, gab, g_ani, _, _, _, genus_src = top2(genus_best)
    s1, sab, s_ani, s2, s2ab, s2_ani, src = top2(species_best)
    rg1, _, _, _, _, _, _ = top2(raw_genus_best)
    rs1, _, _, _, _, _, _ = top2(raw_species_best)

    note = ''
    if unknown:
        note = '%d genome(s) missing from taxonomy' % unknown
    if n_target:
        note = (note + '; ' if note else '') + '%d target-species hit(s) removed' % n_target
    if n_placeholder:
        note = (note + '; ' if note else '') + '%d placeholder hit(s) dropped' % n_placeholder
    if n_description_mapped:
        note = ((note + '; ' if note else '')
                + '%d placeholder hit(s) resolved from genome description' % n_description_mapped)
    return (g1, gab, g_ani, s1, sab, s_ani, s2, s2ab, s2_ani, note, n_hits, genus_src or src,
            n_placeholder, rg1, rs1)


def per_database_top(records, tax, min_ani, exclude_domain, target_names, n=2,
                     rank_level='species', drop_uncultured=True, ani_tiebreak=1.0, known_genera=None):
    """Top-n taxa of EACH database, ranked inside that database only.

    Every sylph run normalises its abundances against its own query, so a percentage from the GTDB run and one
    from the eukaryote run are not on the same scale and must not be ranked against each other.  Returns
  ``{source: {rank_level: [(name, abundance), ...]}}`` (at most n per source per level), counting the same
  hits ``summarise`` counts.  Ranking is by abundance with the same ANI tie-break as ``summarise``.

    ``rank_level='genus'`` is what QC1 scores: the verdict is whether the foreign sequence belongs to the
    right genus, and a sibling species of that genus is the best call a reference database usually allows.
    """
    best = {}  # source -> level -> taxon -> genome -> (abundance, ANI)
    if known_genera is None:
        known_genera = index_named_genera(tax)
    for r in records:
        if r['ani'] and r['ani'] < min_ani:
            continue
        lineage = (tax.get(_norm(r['genome'])) or tax.get(_norm_loose(r['genome'])) or '')
        if not lineage:
            continue
        if exclude_domain and domain_of(lineage) == exclude_domain:
            continue
        if is_target(r, lineage, target_names):
            continue
        _, g, s = ranks(lineage)
        gname = clean(g or 'g__Unclassified')
        if drop_uncultured and is_placeholder(gname):
            mapped_g, mapped_s = description_taxonomy(r.get('desc', ''), known_genera)
            if not mapped_g or is_target(r, 'g__' + mapped_g + ';s__' + mapped_s, target_names):
                continue
            g = 'g__' + mapped_g
            s = 's__' + mapped_s if mapped_s else ''
        for level, raw in (('genus', g or 'g__Unclassified'),
                           ('species', s)):
            if not raw:
                continue
            name = clean(raw)
            d = best.setdefault(r['source'], {}).setdefault(level, {}).setdefault(name, {})
            genome_key = _norm(r['genome']) or _norm_loose(r['genome']) or str(r['genome'])
            cur = d.get(genome_key)
            if cur is None or r['abund'] > cur[0] or (
                    r['abund'] == cur[0] and r['ani'] > cur[1]):
                d[genome_key] = (r['abund'], r['ani'])
    out = {}
    for src, levels in best.items():
        out[src] = {}
        for lv, taxa in levels.items():
            aggregated = []
            for name, genomes in taxa.items():
                abundance = sum(v[0] for v in genomes.values())
                weight = sum(max(v[0], 0.0) for v in genomes.values())
                ani = (sum(max(v[0], 0.0) * v[1] for v in genomes.values()) / weight
                       if weight else max((v[1] for v in genomes.values()), default=0.0))
                aggregated.append((name, abundance, ani))
            ranked = rank_with_tiebreak(aggregated,
                                        ani_tiebreak, n=n)
            out[src][lv] = [(k, a) for k, a, _ in ranked]
    return out



def clean(name):
    return name.split('__', 1)[1].replace('_', ' ') if '__' in name else name


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--profile-dir', required=True,
                    help='directory holding <sample>.<tag>.sylph.tsv files')
    ap.add_argument('--profile-list',
                    help='only use these successful profile basenames, one per line')
    ap.add_argument('--samples', required=True,
                    help='one sample name per line (FASTA stem)')
    ap.add_argument('--taxonomy', action='append', default=[],
                    help='GTDB or RefSeq taxonomy TSV (repeatable)')
    ap.add_argument('--min-ani', type=float, default=90.0,
                    help='ignore hits below this ANI (default 90)')
    ap.add_argument('--ani-tiebreak', type=float, default=1.0,
                    help='abundance decides the ranking; ANI only breaks near-ties: among taxa '
                         'within this many percentage points of the top abundance the higher ANI '
                         'wins (default 1.0; 0 restores the plain abundance order).  Ranking by '
                         'ANI alone is wrong: it measures similarity, not amount.')
    ap.add_argument('--exclude-domain', default='Archaea',
                    help='drop this domain from the report (default Archaea; '
                         'use "" to keep everything)')
    ap.add_argument('--target-species', default='',
                    help='declared species (or genus); its hits are removed so the report answers '
                         '"is there a NON-target species". Comma-separated for several.')
    ap.add_argument('--target-taxa-from-ref', default='',
                    help='FASTA of the declared reference: species names found in its headers are '
                         'added to --target-species (fallback when no name is given)')
    ap.add_argument('--top-k', type=int, default=5,
                    help='how many top taxa per database to report (default 5). '
                         'QC1 scores the genus, so a larger k raises the chance that the right '
                         'genus appears somewhere in the list; note that sylph usually reports only '
                         'one or two genomes per sample per database, so k above ~3 rarely changes '
                         'anything (89.8%% of the 261216 flagged samples had <=2 hits in total).')
    ap.add_argument('--keep-uncultured', dest='drop_uncultured', action='store_false',
                    default=True,
                    help='keep GTDB placeholder taxa (G047199095, ECMA0423, UBA1234, sp047199055) '
                         'in the ranking; by default they are dropped and counted in n_placeholder')
    ap.add_argument('--out', required=True)
    args = ap.parse_args(argv)
    if args.top_k < 1:
        ap.error('--top-k must be >= 1')
    target_names = [x for x in (args.target_species or '').split(',') if x.strip()]
    if args.target_taxa_from_ref and os.path.exists(args.target_taxa_from_ref):
        with open(args.target_taxa_from_ref, encoding='utf-8', errors='ignore') as fh:
            for line in fh:
                if line.startswith('>'):
                    head = line[1:].strip()
                    # NCBI style: ">NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 ..."
                    parts = head.split(None, 1)
                    if len(parts) == 2:
                        w = parts[1].split()
                        if len(w) >= 2 and w[0][:1].isupper() and w[1][:1].islower():
                            target_names.append(w[0] + ' ' + w[1])
                if len(target_names) > 200:
                    break
        target_names = sorted(set(target_names))

    tax = load_taxonomy(args.taxonomy)
    known_genera = index_named_genera(tax) if args.drop_uncultured else {}

    with open(args.samples, encoding='utf-8') as fh:
        samples = [l.strip() for l in fh if l.strip()]

    current = None
    if args.profile_list:
        current = defaultdict(list)
        with open(args.profile_list, encoding='utf-8') as fh:
            for name in dict.fromkeys(line.strip() for line in fh if line.strip()):
                parts = name.rsplit('.', 3)
                if (len(parts) != 4 or parts[-2:] != ['sylph', 'tsv']
                        or not parts[0] or not parts[1] or os.path.basename(name) != name):
                    ap.error('invalid profile basename in --profile-list: ' + name)
                profile = os.path.join(args.profile_dir, name)
                if not os.path.isfile(profile):
                    ap.error('missing listed profile: ' + name)
                current[parts[0]].append(profile)

    files_by_sample = {
        s: sorted(current[s]) if current is not None else
           sorted(glob.glob(glob.escape(os.path.join(args.profile_dir, s)) + '.*.sylph.tsv'))
        for s in samples
    }
    # Fix the entire schema up front. A later sample can be the first one
    # successfully profiled against a particular database.
    db_names = sorted({os.path.basename(f).split('.')[-3]
                       for files in files_by_sample.values() for f in files})
    rows = []
    per_db = {}
    for s in samples:
        files = files_by_sample[s]
        records = []
        for f in files:
            tag = os.path.basename(f).split('.')[-3]
            records.extend(read_profile(f, tag))
        per_db[s] = per_database_top(records, tax, args.min_ani, args.exclude_domain,
                                     target_names, n=args.top_k,
                                     drop_uncultured=args.drop_uncultured,
                                     ani_tiebreak=args.ani_tiebreak, known_genera=known_genera)
        (g1, gab, g1_ani, s1, sab, s1_ani, s2, s2ab, s2_ani, note, n_hits, src,
         n_placeholder, rg1, rs1) = summarise(
            records, tax, args.min_ani, args.exclude_domain, target_names,
            drop_uncultured=args.drop_uncultured, ani_tiebreak=args.ani_tiebreak, known_genera=known_genera)
        source = src or ('none' if not files else 'unassigned')
        margin = (sab - s2ab) if s1 else 0.0
        rows.append([s, clean(g1), '%.2f' % gab, clean(s1), '%.2f' % sab,
                     clean(s2), '%.2f' % s2ab, '%.4f' % margin,
                     source, n_hits, note, 'yes' if n_hits else 'no',
                     n_placeholder, clean(rg1), clean(rs1),
                     '%.2f' % g1_ani, '%.2f' % s1_ani, '%.2f' % s2_ani])
        extra = []
        for db in sorted(db_names):
            levels = per_db[s].get(db, {})
            # genus first: this is what QC1 scores
            for lv in ('genus', 'species'):
                tops = levels.get(lv, [])
                for k in range(args.top_k):
                    extra.extend([tops[k][0], '%.2f' % tops[k][1]] if k < len(tops)
                                 else ['', '0.00'])
            # back-compat aliases: <db>_top1 / <db>_top2 are the species-level top-2
            sp_tops = levels.get('species', [])
            for k in range(2):
                extra.extend([sp_tops[k][0], '%.2f' % sp_tops[k][1]] if k < len(sp_tops)
                             else ['', '0.00'])
        rows[-1].extend(extra)

    with open(args.out, 'w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        head = ['sample', 'top_genus', 'genus_abund', 'top_species',
                'species_abund', 'second_species', 'second_abund',
                'margin', 'source', 'n_hits', 'note', 'non_target',
                'n_placeholder', 'raw_top_genus', 'raw_top_species',
                'top_genus_ani', 'top_species_ani', 'second_species_ani']
        for db in sorted(db_names):         # per database: its own top-k (ranked inside the database only)
            for lv in ('genus', 'species'):
                for k in range(1, args.top_k + 1):
                    head += ['%s_%s_top%d' % (db, lv, k), '%s_%s_top%d_abund' % (db, lv, k)]
            # back-compat aliases, identical to <db>_species_top1 / _top2
            head += ['%s_top1' % db, '%s_top1_abund' % db,
                     '%s_top2' % db, '%s_top2_abund' % db]
        w.writerow(head)
        w.writerows(rows)
    print('wrote %s (%d samples, top-k %d, uncultured %s)'
          % (args.out, len(rows), args.top_k,
             'dropped' if args.drop_uncultured else 'kept'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
