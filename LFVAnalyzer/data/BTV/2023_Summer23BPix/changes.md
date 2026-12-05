## Changes: 2026-11-05 (Fix light shape SF in 20-30 GeV bin)

Merge Request: [!1](https://gitlab.cern.ch/cms-analysis-corrections/BTV/Run3-23DSep23-Summer23BPix-NanoAODv12/-/merge_requests/1)

Fix light shape SF in 20-30 GeV due to bad underflow bin.
In the previous version, the 20-30 GeV was not defined in the JSON.
As a consequence, it was considered as a flow bin.
This MR correctly defines the 20-30 GeV for light jet SFs.
All the other SFs are unchanged.
