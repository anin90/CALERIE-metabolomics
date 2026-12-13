################################################
# safe_write.R
#
# Writing a graphics device straight onto the OneDrive-synced Output
# folder is unreliable. R's pdf() device writes incrementally, seeking
# within a handle it holds open for the whole plot; OneDrive's file
# provider can interrupt that, and the run dies with
#
#   Error in grid.newpage() : write failed
#   Error in grDevices::dev.off() : write failed
#
# leaving a zero-byte file behind. A bulk write to the same folder
# succeeds at full speed, so the volume is fine - it is the long-held
# handle that is not. PNG writes have not failed, because they are
# written once at close, but they go through the same path here so there
# is one rule rather than two.
#
# safe_ggsave() renders to the local temporary directory and copies the
# finished file across in a single operation.
################################################

safe_ggsave <- function(filename, plot = ggplot2::last_plot(), ...) {
  ext <- tools::file_ext(filename)
  tmp <- tempfile(fileext = if (nzchar(ext)) paste0(".", ext) else "")

  # A device left open by an earlier failed write would capture this plot.
  while (!is.null(grDevices::dev.list())) grDevices::dev.off()

  ggplot2::ggsave(tmp, plot = plot, ...)

  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  if (!file.copy(tmp, filename, overwrite = TRUE)) {
    warning("Could not copy ", basename(filename), " to ", dirname(filename),
            "; the rendered file is at ", tmp)
  } else {
    unlink(tmp)
  }
  invisible(filename)
}


# ------------------------------------------------------------------
# Raw device equivalents, for the multi-page PDFs that are built with
# pdf() ... dev.off() rather than ggsave(). safe_pdf() opens the device
# on a temporary file and remembers where the finished PDF belongs;
# safe_dev_off() closes it and copies it there. A dev.off() on any other
# device behaves exactly as before.
# ------------------------------------------------------------------

.safe_dev_targets <- new.env(parent = emptyenv())

safe_pdf <- function(file, ...) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp, ...)
  assign(as.character(grDevices::dev.cur()),
         list(tmp = tmp, dest = file), envir = .safe_dev_targets)
  invisible(tmp)
}

safe_dev_off <- function(which = grDevices::dev.cur()) {
  key <- as.character(which)
  rec <- if (exists(key, envir = .safe_dev_targets)) {
    get(key, envir = .safe_dev_targets)
  } else NULL

  res <- grDevices::dev.off(which)

  if (!is.null(rec)) {
    rm(list = key, envir = .safe_dev_targets)
    dir.create(dirname(rec$dest), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(rec$tmp, rec$dest, overwrite = TRUE)) {
      warning("Could not copy ", basename(rec$dest), " to ",
              dirname(rec$dest), "; the rendered PDF is at ", rec$tmp)
    } else {
      unlink(rec$tmp)
      message("Wrote ", rec$dest)
    }
  }
  invisible(res)
}
