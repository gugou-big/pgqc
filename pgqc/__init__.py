"""pgqc — quality control for pangenome graphs and their companion assemblies.

Scope: assembly-level and graph-level integrity and consistency of a *built*
pangenome graph.  No read-level QC, no gene annotation, no BUSCO.
"""

__version__ = "0.2.1"

# Bumped when the on-disk layout of an output directory changes in a way that
# makes older outputs unreadable by this version.
OUTPUT_FORMAT_VERSION = 1
