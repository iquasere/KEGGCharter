KEGGCharter for Galaxy
========================

KEGGCharter displays genomic potential and expression measurements on KEGG
pathway maps. Use it to explore which taxa contribute to pathway functions
and compare their expression across samples.

Inputs
------

Upload a tab-separated table (TSV) with a header row, then select:

* **Annotations:** at least one column containing KEGG gene IDs
  (e.g. ``hsa:1956``), KOs (``K00844``), EC numbers (``2.7.1.1``), or
  COG IDs (``COG0001``). Separate multiple IDs in a cell with commas.
* **Expression:** one or more numeric sample columns. If measurements are
  unavailable, choose mock quantification to assign 1 to each input row.
* **Taxonomy:** a column of organism names, or a single community label
  when separate taxonomic assignments are unavailable.
* **Pathways:** comma-separated KEGG pathway numbers, such as ``00680``
  for methane metabolism or ``04814`` for motor proteins.

Convert Excel files to TSV before uploading. KEGG resources are retrieved
online, so generating maps may take time.

Outputs
-------

* **Pathway gallery:** view the generated maps together in Galaxy.
* **Taxonomy maps (PNG):** colours identify taxa associated with each
  pathway function; remaining taxa are grouped as Other taxa.
* **Expression maps (PNG):** coloured tiles compare samples within each
  pathway box, using the summed expression of its mapped functions.
* **Map tables (TSV):** taxa and expression values represented in each box.
* **Annotated input and charting data (TSV):** retrieved annotations and
  the data used to draw the maps.
* **Run metadata and log:** settings and execution details.

Open the gallery or individual images using Galaxy's history eye icon.
Taxonomy colours indicate presence, not relative abundance. Expression maps
show supplied measurements; they do not calculate statistical significance.

An optional colour-scale ceiling makes all values above a chosen threshold
use the highest colour, helping reveal lower-expression functions. This
changes the colours only; exported expression totals remain unchanged.

More information
----------------

See the `KEGGCharter documentation
<https://github.com/iquasere/KEGGCharter>`_ for examples and background.
