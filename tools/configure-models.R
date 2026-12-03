rstantools::rstan_config()

# rstantools can update a generated model header without rewriting its .cc
# wrapper. In an incremental source install, make only tracks the wrapper.
headers <- Sys.glob("src/stanExports_*.h")
for (header in headers) {
  wrapper <- sub("\\.h$", ".cc", header)
  object <- sub("\\.h$", ".o", header)
  if (file.exists(wrapper) && file.exists(object) && file.mtime(header) > file.mtime(object))
    Sys.setFileTime(wrapper, Sys.time())
}
