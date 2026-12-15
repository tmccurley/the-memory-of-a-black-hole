# Completed internal checks

The release was rebuilt in a separate working directory that initially contained only code, inputs, analysis notes, documentation and the replay script. With PYTHONPATH unset the command `bash replay.sh --pdf` regenerated both top-level result tables, the 16 results CSVs, 11 figure PDFs and the report. All 18 data tables matched docs/tables.sha256 byte for byte. All 13 report pages rendered identically with PyMuPDF at default resolution. PDF byte hashes can change with metadata.

All four upstream manifests passed. We verified the STScI range digests against the cached input ranges after packing. The script checks membership by a second grouping of integration rows and recomputes projected products via a polynomial fit on the 26 combinations of visit and sample. Stage 50 source products on their original windows match within floating-point tolerance. Camera IDs and timing, both-pixel acceptance, array geometry and partial coverage are checked in the code.

These checks test implementation consistency. They cannot eliminate selection bias or validate the absolute calibration. The authoring assistant performed them. No separate student, external reviewer or additional observing team evaluated the new results.
