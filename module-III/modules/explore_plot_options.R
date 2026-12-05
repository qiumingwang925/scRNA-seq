# Generate colors from the full identity list so filtering and ordering never
# change the color assigned to a cell type.
explore.cell.palette <- function(obj) {
  types <- levels(obj)
  seeds <- c("#F8000D", "#F9D216", "#228833", "#0DCFFE")
  colors <- withr::with_seed(42, Polychrome::createPalette(
    max(length(types), length(seeds)), seedcolors = seeds
  ))
  setNames(unname(colors[seq_along(types)]), types)
}

explore.order.input <- function(id, label) {
  selectizeInput(id, label, choices = NULL, multiple = TRUE,
                 options = list(plugins = list("drag_drop")))
}

explore.filter.input <- function(id, label, placeholder = "Select cell types") {
  selectizeInput(id, label, choices = NULL, multiple = TRUE,
                 options = list(plugins = list("remove_button", "drag_drop"),
                                placeholder = placeholder))
}

explore.update.order <- function(session, id, choices) {
  updateSelectizeInput(session, id, choices = choices, selected = choices)
}

# Omitted values remain in the plot, after the explicitly ordered values.
explore.ordered.levels <- function(values, order = NULL) {
  available <- unique(as.character(values[!is.na(values)]))
  c(intersect(order, available), setdiff(available, order))
}

explore.split.levels <- function(obj, column) {
  if (is.null(obj) || !isTRUE(column %in% colnames(obj[[]]))) {
    return(character())
  }
  explore.ordered.levels(obj[[]][[column]])
}

explore.split.order.ui <- function(ns, split.id, order.id) {
  conditionalPanel(
    condition = sprintf("input['%s'] && input['%s'] != 'None'", ns(split.id), ns(split.id)),
    explore.order.input(ns(order.id), "Split Order (drag to reorder)")
  )
}

explore.bind.split.order <- function(session, id, groups) {
  observeEvent(groups(), {
    explore.update.order(session, id, groups())
  }, ignoreNULL = FALSE)
}
