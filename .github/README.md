# WSClean (GitHub copy)

This is a copy of [WSClean](https://gitlab.com/aroffringa/wsclean), which is developed on GitLab. See the upstream [README](../README) and the [manual](https://wsclean.readthedocs.io/).

| Branch | Contents |
|---|---|
| [`master`](https://github.com/AlecThomson/wsclean/tree/master) | Exact copy of `master` on GitLab. Do not commit to it. |
| `github` (default) | `master` plus the two files below. The WSClean source is unchanged. |
| [`wgridrs`](https://github.com/AlecThomson/wsclean/tree/wgridrs) | `master` plus the wgridrs gridder. Used as a submodule by [wgrid-rs](https://github.com/AlecThomson/wgrid-rs), so never rebase or force-push it. |

`github` adds only:

- `.github/README.md`: this note
- `.github/workflows/sync-upstream.yml`: updates `master`, `github` and `wgridrs` from GitLab every day

[See the full difference between `master` and `github`](https://github.com/AlecThomson/wsclean/compare/master...github).

`github` exists because GitHub only runs scheduled workflows from the default branch. Start new work from `master`, so that it can go upstream without these files.
