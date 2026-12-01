# Processing workflows

[{exotic}: HMP gut processing](exotic/) contains the submitted gut analysis scripts and their accompanying run metadata. The multi-site run, including download, trimming, human-read removal, KrakenUniq/Bracken, and the QC rebuild, is in [`exotic/hmp_1939_pipeline_scripts/`](exotic/hmp_1939_pipeline_scripts/). Its species matrices and QC tables are the draft release [`releases/hmp1/exotic-002/`](../../releases/hmp1/exotic-002/). See each workflow README for the original execution assumptions.

Future wrappers should invoke pinned upstream pipelines using the selected profile. Avoid hard-coded cluster paths or credentials in new wrappers; site-specific settings belong in local configuration.
