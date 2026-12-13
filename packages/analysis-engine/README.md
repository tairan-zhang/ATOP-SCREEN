# ATOP-SCREEN analysis engine

The worker reads one JSON request per line and returns a response with the same `id`. Progress messages go to stderr. The `process_data` command analyzes a count table, and `gsea` enriches its ranked genes with a GMT file.

Runtime setup for contributors is covered in the [Windows 11 x64](../../docs/WINDOWS-BUILD.md) and [macOS 14+ (Apple silicon)](../../docs/DEVELOPMENT.md#macos) build guides.

The following example uses the macOS launcher from the repository root.

```sh
scripts/packaged-rscript-macos-arm64.sh packages/analysis-engine/inst/worker/analysis_worker.R
```

Submit a request with an absolute input path and output directory. The [container example](../../packaging/container/example-request.jsonl) shows the command and sample mappings. The [analysis guide](../../docs/REPRODUCIBILITY.zh-CN.md) explains comparison designs and saved run settings.
