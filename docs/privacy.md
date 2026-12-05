<!-- Generated from README.md by tools/make_docs.py: edit README.md and run python tools/make_docs.py. -->

# Privacy and terms of use

## Privacy

mmcif-tools collects no personal data and keeps no data. The tools run on your computer: they read the files you
give them and write their results to standard output or to new files. They contain no telemetry or analytics and
send nothing to the authors or to anyone else.

- **`mmcif_fetch`** is the only tool that uses the network. It downloads the entry you name from the RCSB PDB
  (files.rcsb.org) or the AlphaFold Protein Structure Database (alphafold.ebi.ac.uk), and sends them only the
  entry's identifier, as any download from these sites does. Their own privacy policies apply.
- **Installing** mmcif-tools with pip downloads it from PyPI, under PyPI's privacy policy.
- **The Claude plugin** ([`plugins/mmcif-tools`](https://github.com/matteo-cagiada/mmcif-tools/blob/main/plugins/mmcif-tools)) is a file of instructions: it contains no
  code and collects nothing. When Claude uses it, Claude runs the tools as described here, and your use of Claude
  is covered by Anthropic's privacy policy.
- **The website** is served by GitHub Pages, under GitHub's privacy statement. The in-browser app downloads Pyodide
  from the jsDelivr CDN and mmcif-tools from PyPI, then runs the tools inside your browser: the files you open
  there do not leave your computer.

For questions about privacy, open an issue at https://github.com/matteo-cagiada/mmcif-tools/issues.

## Terms of use

mmcif-tools, its documentation and its Claude plugin are free software under the
[Apache License 2.0](https://github.com/matteo-cagiada/mmcif-tools/blob/main/LICENSE). There is no service, account
or fee. The software is provided "as is", without warranties or conditions of any kind: check the results before
you rely on them. The license gives the full terms.
