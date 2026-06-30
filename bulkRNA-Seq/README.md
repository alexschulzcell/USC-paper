# Bulk RNA-seq support

The final public bulk RNA-seq support script is:

```text
bulkRNA-Seq/revision/10_bulkVolcanos.R
```

It reads differential-expression result tables from paths configured through the local override:

```text
scRNA-Seq/revision/00_revision_config.local.R
```

The script supports the final manuscript volcano panels by highlighting selected lineage-associated genes and writing regenerated plot files to:

```text
scRNA-Seq/revision/revision_outputs/bulk/
```

Older exploratory bulk scripts are archived under:

```text
archive/legacy_R1/bulkRNA-Seq/
```
