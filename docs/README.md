# docs

Documentation that does not fit in the main README:

- `structure.md`: what goes in each folder.
- `decisions.md`: the decision log (what we chose, when and why).
- `software-versions.txt`: readable list of the installed packages on
  osx-arm64, generated with `pixi list --explicit > docs/software-versions.txt`.
  The exact versions for every platform are in `pixi.lock`.
- `rulegraph.dot` and `rulegraph.svg`: the workflow's rule graph, generated
  with `pixi run rulegraph`.
