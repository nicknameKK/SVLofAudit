# SVLofAudit v0.1.0 release checklist

**2026-12-12 · Pre-release validation**  
The release candidate passed local integrity checks and the Linux cluster acceptance suite. This record covers the pre-publication cluster checks. Hosted CI and a tagged release are separate steps. The Phase 4 study used **0.1.0a7**.

## Scope and decision rules

- [x] Compared the parsed TOML with the sealed baseline after removing the private executable path and environment name. Every other value matches. Schema version remains `0.1.0a7`. The packaged settings match `config/defaults.toml` byte for byte.
- [x] Checked the scientific modules against the frozen sources. The compatibility layer supplies strict zip semantics on Python 3.8–3.9 and a path containment check on older Python. The decision rules are unchanged.
- [x] Verified `--version`, help for every subcommand, and `doctor`. Tested CLI override, environment selection, PATH discovery and failure on an unavailable executable. The actual projection filters include `-p 0.30 -N 10 --outn 10 --outs 0.30 --outc 0`.
- [x] Built a source archive first and a wheel from that archive using `python -m build` inside a dedicated offline build environment. Verified source archive contents, installed the same wheel in five separate clean virtual environments and ran `pip check`. Each interpreter imported the installed package from its own site-packages.
- [x] Ran the tests and both demos from the unpacked source distribution with minimap2 2.31-r1302 and miniprot 0.18-r281 on Linux. Each demo has a sequence-only and RNA arm, yielding 14 and 10 expected rows respectively. Combined input, scripts and documentation occupy 518,723 bytes.
- [x] Refreshed the English and Chinese README files and included `docs/assets/banner.png` in the repository and source archive. The author metadata reads KAI XIA. Only `METADATA` and `RECORD` changed inside the wheel. The package modules, settings and tests are byte-identical to the previously validated 0.1.0 distribution.

## Installed-wheel results

| Python | Tests | Synthetic, seconds | Plant mini, seconds | Total, seconds | Exact demo rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3.8.18 | 130/130 | 3.760 | 3.056 | 6.816 | 24/24 |
| 3.9.23 | 130/130 | 1.786 | 1.594 | 3.380 | 24/24 |
| 3.10.18 | 130/130 | 2.024 | 1.545 | 3.569 | 24/24 |
| 3.11.18 | 130/130 | 3.462 | 3.335 | 6.797 | 24/24 |
| 3.12.10 | 130/130 | 1.789 | 1.604 | 3.393 | 24/24 |

Each run used an LSF allocation of 12 cores on one host in the normal queue. Each demo arm used one worker. Times include launching the examples, prediction, scoring and report generation. They exclude installation and the additional independent checksum pass. Cluster dependencies were built or downloaded separately. Local pysam 0.23.3 was compiled for offline FASTA access on glibc 2.17 with remote I/O, bzip2 and LZMA disabled. No external binary or private dependency wheel is bundled.

## Byte-level comparison to 0.1.0a7

The original 0.1.0 acceptance run used the Python 3.11 installation with a private copy of the frozen indexed evaluation adapter. Only its expected version string changed. These real-data results are retained from that run. The documentation refresh repeated the five-version unit tests and demos without rerunning the real cohorts. The public `run` command was exercised by the demos. The real-data comparison used the same input hashes, aligner binaries and candidate keys as Phase 4. The comparison covered the entire `predictions/audit.tsv`, including header, order and all fields. Logs, paths and runtime metadata naturally differ.

| Dataset | Mode | Rows | Preparation exceptions, both versions | Byte differences |
| --- | --- | ---: | ---: | ---: |
| Arabidopsis Ler → Col-0 | Sequence only | 540 | 41 | 0 |
| Arabidopsis Ler → Col-0 | Two input RNA libraries | 540 | 41 | 0 |
| Radish NAU-RG → QS | Sequence only | 575 | 0 | 0 |

The 1,655 compared rows span 1,115 distinct events. The 41 Ler reference model exceptions recur in both modes and remain visible. This regression establishes identical outputs for the tested subset. It does not establish a biological false-rescue rate or retest the other Phase 4 cohorts. See the [interpretation limits](../README.md#limitations--citation).

## Distribution integrity

| File | Bytes | SHA256 |
| --- | ---: | --- |
| `svlofaudit-0.1.0-py3-none-any.whl` | 78,015 | `4543e39e241d4ea7a120c2c1f227706e80d9f07d2227948f7009ae9c1ba8d74a` |
| `svlofaudit-0.1.0.tar.gz` | 1,194,585 | `de090341581781daeecc1239e8ce259a4fd9bb8869ae9de920f2ceaca54fb3f3` |

Verify a local copy from the directory containing the two artifacts and `RELEASE_SHA256SUMS.txt`. For a fresh acceptance run, start in a clean directory with the aligners on PATH and Python package dependencies available.

```bash
sha256sum -c RELEASE_SHA256SUMS.txt
python -m venv verify-env
. verify-env/bin/activate
python -m pip install ./svlofaudit-0.1.0-py3-none-any.whl
python -m pip check
svlofaudit doctor
tar -xzf svlofaudit-0.1.0.tar.gz
cd svlofaudit-0.1.0
python -m unittest discover -s tests -v
python examples/demo_synthetic/run_demo.py --out ../demo-synthetic
python examples/demo_plant_mini/run_demo.py --out ../demo-plant
```

## Publication controls

- [x] Included MIT license, citation metadata, bilingual documentation, changelog, public fixtures, independent score checks and a Python 3.8–3.12 CI matrix.
- [x] Kept cluster adapters, raw data, private logs, run archives and build outputs outside the Git file list. Only the public linear baseline needed by the tests is included from the benchmarks directory.
- [ ] Confirm author and copyright information and the proposed public file list.
- [ ] After explicit approval, publish the reviewed tree and confirm that the hosted CI matrix passes before creating the release.
- [ ] Match any published distribution assets to the two SHA256 values above. Record the public commit and tag when available.
