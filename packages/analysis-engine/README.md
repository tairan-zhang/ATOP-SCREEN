# ATOP-SCREEN analysis engine

The worker reads one JSON request per line and returns a response with the same `id`. Progress messages go to stderr. The `process_data` command analyzes a count table, and `gsea` enriches its ranked genes with a GMT file.

On Apple silicon, use the [source build instructions](../../docs/DEVELOPMENT.md) to provision the runtime, then run the included example from the repository root:

```sh
scripts/packaged-rscript-macos-arm64.sh packages/analysis-engine/inst/worker/analysis_worker.R
```

Submit a request with an absolute input path and output directory. The [container example](../../packaging/container/example-request.jsonl) shows the command and sample mappings. The [analysis guide](../../docs/REPRODUCIBILITY.zh-CN.md) explains comparison designs and saved run settings.
