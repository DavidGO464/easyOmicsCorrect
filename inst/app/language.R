# Only the presentation layer is translated. Never translate sample IDs, method
# IDs, user data or the machine-readable schema of a downloaded analysis.
read_dictionary <- function(name) {
  utils::read.delim(
    system.file("app", name, package = "easyOmicsCorrect", mustWork = TRUE),
    sep = "|",
    quote = "",
    comment.char = "",
    colClasses = "character",
    fileEncoding = "UTF-8",
    check.names = FALSE,
    row.names = 1
  )
}
labels <- read_dictionary("labels.tsv")
messages <- read_dictionary("messages.tsv")
label_text <- function(key, language) {
  stopifnot(all(key %in% rownames(labels)))
  labels[key, language]
}
# Static labels are switched in place. Re-rendering the file inputs or role
# controls on a language change would discard the user's mapping.
caption <- function(key) {
  span(
    span(class = "text-en", lang = "en", label_text(key, "en")),
    span(class = "text-es", lang = "es", label_text(key, "es"))
  )
}
choice_group <- function(id, keys, inline = FALSE) {
  checkboxGroupInput(
    id,
    caption(id),
    choiceNames = lapply(keys, function(k) {
      if (k %in% rownames(labels)) caption(k) else k
    }),
    choiceValues = keys,
    inline = inline
  )
}
choice_input <- function(
  id,
  values,
  label = caption(id),
  empty = "choose",
  literal = FALSE,
  selected = values[1]
) {
  options <- lapply(values, function(value) {
    key <- if (!nzchar(value)) empty else value
    translate <- !nzchar(value) || (!literal && key %in% rownames(labels))
    en <- if (translate) label_text(key, "en") else value
    es <- if (translate) label_text(key, "es") else value
    tags$option(
      value = value,
      selected = if (value == selected) "selected",
      `data-en` = en,
      `data-es` = es,
      en
    )
  })
  div(
    class = "form-group shiny-input-container",
    tags$label(class = "control-label", `for` = id, label),
    div(tags$select(
      id = id,
      class = "shiny-input-select form-control",
      options
    ))
  )
}
translate_messages <- function(values, language) {
  if (language == "en") {
    return(values)
  }
  translate_part <- function(part) {
    if (part %in% rownames(messages)) {
      return(messages[part, "es"])
    }
    prefixes <- c(
      "install " = "Instala ",
      "Install or repair " = "Instala o repara ",
      "Install " = "Instala ",
      "Unknown column " = "Columna desconocida ",
      "Insufficient correlated donors for " = "Donantes correlacionados insuficientes para ",
      "Unstable truncated-normal fit for " = "Ajuste normal truncado inestable para "
    )
    for (prefix in names(prefixes)) {
      if (startsWith(part, prefix)) {
        return(paste0(prefixes[[prefix]], substring(part, nchar(prefix) + 1)))
      }
    }
    # Keep external package diagnostics verbatim for troubleshooting.
    if (nzchar(part)) paste(label_text("detail", language), "·", part) else ""
  }
  vapply(
    values,
    function(message) {
      if (is.na(message)) {
        return(NA_character_)
      }
      paste(
        vapply(
          strsplit(message, " / ", fixed = TRUE)[[1]],
          translate_part,
          character(1)
        ),
        collapse = " / "
      )
    },
    character(1),
    USE.NAMES = FALSE
  )
}
display_table <- function(data, language) {
  for (column in names(data)) {
    x <- data[[column]]
    if (is.logical(x)) {
      data[[column]] <- ifelse(
        x,
        label_text("yes", language),
        label_text("no", language)
      )
    }
    if (column == "reason") {
      data[[column]] <- translate_messages(x, language)
    }
    if (column == "state") {
      data[[column]] <- label_text(x, language)
    }
    if (column == "normalization") {
      data[[column]][x == "none"] <- label_text("none", language)
    }
  }
  names(data) <- label_text(names(data), language)
  data
}
