# parts/

Put your own parts here, one folder each: `parts/<name>/part.toml` plus the STL it points to. Everything in this
folder except this README is git-ignored, so your geometry never ends up in a commit. Start a new part with

```bash
flowbench init path/to/part.stl --units mm --kind exhaust --out parts/my_header/part.toml
```

(copy or move the STL into `parts/my_header/` first if you want the config to use a relative path).
