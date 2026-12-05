## ABOUTME: UMAP cell-type visualization with interactive selection, highlighting, and gene expression.
## ABOUTME: Three sub-tabs: interactive lasso/re-UMAP, high-res figure generation, and gene (co-)expression plots.

# Helper: detect best UMAP reduction and SNN graph for a given Seurat object
detect.slots.for <- function(obj) {
  red.name <- grep("umap", Reductions(obj), value = TRUE, ignore.case = TRUE)
  # Prefer umap_subset if it exists (from re-UMAP), otherwise first umap match
  if (length(red.name) == 0) {
    red.name <- "umap"
  } else if ("umap_subset" %in% red.name) {
    red.name <- "umap_subset"
  } else {
    red.name <- red.name[1]
  }
  graph.name <- grep("snn", Graphs(obj), value = TRUE, ignore.case = TRUE)[1]
  list(reduction = red.name, graph = graph.name)
}

# Helper: FeaturePlot with colored points on top and larger than grey points
reorder.feature.plot <- function(obj, features, reduction, cells = NULL,
                                 blend = FALSE, pt.size.bg = 0.5, pt.size.fg = 1.5) {
  if (blend) {
    p <- FeaturePlot(obj, features = features, reduction = reduction,
                     cells = cells, blend = TRUE, order = TRUE)
    # blend returns a list of plots; adjust point sizes on each
    if (is.list(p) && !inherits(p, "gg")) {
      p <- lapply(p, function(pp) {
        pp + theme_minimal()
      })
      return(patchwork::wrap_plots(p))
    }
    return(p + theme_minimal())
  }

  # Single gene: build plot with grey background layer + colored foreground layer
  p <- FeaturePlot(obj, features = features, reduction = reduction,
                   cells = cells, order = TRUE)
  # Reorder layers: grey cells as small background, expressing cells as larger foreground
  plot.data <- p$data
  expr.col <- features[1]
  if (!expr.col %in% colnames(plot.data)) {
    return(p + theme_minimal())
  }
  bg <- plot.data[plot.data[[expr.col]] == 0, ]
  fg <- plot.data[plot.data[[expr.col]] > 0, ]
  x.col <- colnames(plot.data)[1]
  y.col <- colnames(plot.data)[2]

  ggplot() +
    geom_point(data = bg, aes(x = .data[[x.col]], y = .data[[y.col]]),
               color = "lightgrey", size = pt.size.bg) +
    geom_point(data = fg, aes(x = .data[[x.col]], y = .data[[y.col]],
                               color = .data[[expr.col]]),
               size = pt.size.fg) +
    scale_color_gradientn(colors = c("lightgrey", "blue")) +
    labs(x = x.col, y = y.col, color = expr.col) +
    theme_minimal()
}

mod.explore.umap.ui <- function(id) {
  ns <- NS(id)
  tabPanel("UMAP",
    tabsetPanel(
      # Sub-tab 1: Interactive Selection
      tabPanel("Interactive Selection",
        sidebarLayout(
          sidebarPanel(width = 4,
            radioButtons(ns("display.mode"), "Display UMAP from:",
                         choices = c("All cells" = "full",
                                     "Selected cells (subset)" = "subset"),
                         selected = "full"),
            conditionalPanel(
              condition = sprintf("input['%s'] == 'full'", ns("display.mode")),
              explore.order.input(ns("full.order"), "Cell Type Order (drag to reorder)")
            ),
            conditionalPanel(
              condition = sprintf("input['%s'] == 'subset'", ns("display.mode")),
              explore.order.input(ns("subset.order"), "Cell Type Order (drag to reorder)"),
              helpText("1. Lasso select cells in 'All cells' mode."),
              helpText("2. Switch to 'Selected cells' mode."),
              numericInput(ns("subset.pcs"), "PCs for re-UMAP", value = 30, min = 5, max = 100),
              actionButton(ns("run.subset.umap"), "Run UMAP on Selection",
                           class = "btn-warning", style = "width:100%"),
              hr()
            ),
            actionButton(ns("reset.umap"), "Reset Everything",
                         class = "btn-danger", style = "width:100%"),
            br(), br(),
            verbatimTextOutput(ns("cell.stat.box"))
          ),
          mainPanel(width = 8,
            plotlyOutput(ns("umap.interactive"), height = "800px")
          )
        )
      ),
      # Sub-tab 2: Highlight View
      tabPanel("Highlight View",
        sidebarLayout(
          sidebarPanel(width = 4,
            explore.filter.input(ns("select.idents"), "Cell Types to Highlight (select or drag to reorder)"),
            fluidRow(
              column(6, actionButton(ns("btn.select.all"), "Select All",
                                     class = "btn-info", style = "width:100%")),
              column(6, actionButton(ns("btn.clear.all"), "Clear",
                                     class = "btn-default", style = "width:100%"))
            ),
            hr(),
            selectInput(ns("highlight.split.by"), "Split By (optional):",
                        choices = c("None"), selected = "None"),
            explore.split.order.ui(ns, "highlight.split.by", "highlight.split.order"),
            conditionalPanel(
              condition = sprintf("input['%s'] != 'None'", ns("highlight.split.by")),
              numericInput(ns("highlight.grid.ncol"), "Grid Columns", value = 2, min = 1, max = 6)
            ),
            hr(),
            h4("Download Figure (.png)"),
            numericInput(ns("fig.highlight.w"), "Width (inches)", value = 8, min = 2, max = 20),
            numericInput(ns("fig.highlight.h"), "Height (inches)", value = 6, min = 2, max = 20),
            downloadButton(ns("download.highlight"), "Download Figure (.png)", class = "btn-success")
          ),
          mainPanel(width = 8,
            plotOutput(ns("umap.static"), height = "800px")
          )
        )
      ),
      # Sub-tab 3: Gene Expression
      tabPanel("Gene Expression",
        sidebarLayout(
          sidebarPanel(width = 4,
            radioButtons(ns("expr.mode"), "Mode:",
                         choices = c("Expression" = "single",
                                     "Co-expression" = "blend"),
                         selected = "single"),
            # Single gene expression controls
            conditionalPanel(
              condition = sprintf("input['%s'] == 'single'", ns("expr.mode")),
              textInput(ns("gene.name"), "Gene Name", placeholder = "e.g. Cd68"),
              selectInput(ns("split.by"), "Split By (optional):",
                          choices = c("None"), selected = "None"),
              explore.split.order.ui(ns, "split.by", "split.order"),
              numericInput(ns("grid.ncol"), "Grid Columns", value = 2, min = 1, max = 6)
            ),
            # Co-expression controls
            conditionalPanel(
              condition = sprintf("input['%s'] == 'blend'", ns("expr.mode")),
              textInput(ns("gene1"), "Gene 1", placeholder = "e.g. Cd68"),
              textInput(ns("gene2"), "Gene 2", placeholder = "e.g. Cx3cr1"),
              selectInput(ns("coexpr.meta"), "Subset by Metadata Column:",
                          choices = c("None"), selected = "None"),
              conditionalPanel(
                condition = sprintf("input['%s'] != 'None'", ns("coexpr.meta")),
                selectInput(ns("coexpr.ident"), "Select Identity:",
                            choices = c("All"), selected = "All")
              )
            ),
            actionButton(ns("run.expr"), "Generate Plot",
                         class = "btn-success", style = "width:100%"),
            hr(),
            h4("Download Figure (.png)"),
            numericInput(ns("fig.expr.w"), "Width (inches)", value = 8, min = 2, max = 20),
            numericInput(ns("fig.expr.h"), "Height (inches)", value = 6, min = 2, max = 20),
            downloadButton(ns("download.expr"), "Download Figure (.png)", class = "btn-success")
          ),
          mainPanel(width = 8,
            plotOutput(ns("plot.expr"), height = "800px")
          )
        )
      )
    )
  )
}

mod.explore.umap.server <- function(id, shared.data) {
  moduleServer(id, function(input, output, session) {
    active.obj <- reactiveVal(NULL)
    selected.cell.ids <- reactiveVal(NULL)

    full.palette <- reactive({
      req(shared.data())
      explore.cell.palette(shared.data())
    })

    interactive.obj <- reactive({
      req(shared.data())
      if (identical(input$display.mode, "subset")) active.obj() else shared.data()
    })

    explore.bind.split.order(session, "highlight.split.order", reactive({
      explore.split.levels(shared.data(), input$highlight.split.by)
    }))
    explore.bind.split.order(session, "split.order", reactive({
      explore.split.levels(shared.data(), input$split.by)
    }))

    # Initialize when data is uploaded
    observe({
      req(shared.data())
      active.obj(shared.data())
      selected.cell.ids(NULL)
      ident.levels <- levels(shared.data())
      explore.update.order(session, "full.order", ident.levels)
      explore.update.order(session, "subset.order", ident.levels)
      updateSelectizeInput(session, "select.idents",
                        choices = ident.levels, selected = ident.levels)
      # Populate metadata selectors
      split.choices <- split.by.choices(shared.data())
      updateSelectInput(session, "highlight.split.by",
                        choices = c("None", split.choices), selected = "None")
      updateSelectInput(session, "split.by",
                        choices = c("None", split.choices), selected = "None")
      # Co-expression subsetting still spans all categorical columns
      updateSelectInput(session, "coexpr.meta",
                        choices = c("None", get.categorical.meta(shared.data())), selected = "None")
    })

    # Reactive for detected slots on active object
    detect.slots <- reactive({
      req(active.obj())
      detect.slots.for(active.obj())
    })

    # ---- SUB-TAB 1: INTERACTIVE SELECTION ----

    # Capture lasso selection
    observeEvent(plotly::event_data("plotly_selected", source = "umap.lasso"), {
      sel <- plotly::event_data("plotly_selected", source = "umap.lasso")
      if (!is.null(sel) && !is.null(sel$customdata)) {
        ids <- unique(as.character(sel$customdata))
        selected.cell.ids(ids)
        showNotification(
          paste(length(ids), "cells selected. Switch to 'subset' mode to compute."),
          type = "message")
      }
    })

    # Run re-UMAP on selected cells
    observeEvent(input$run.subset.umap, {
      req(selected.cell.ids())

      withProgress(message = "Computing subset UMAP...", value = 0, {
        tryCatch({
          sub <- subset(shared.data(), cells = selected.cell.ids())
          slots <- detect.slots.for(sub)
          incProgress(0.3, detail = "Running UMAP")

          # Prefer PCA/integrated reduction; fall back to graph-based UMAP
          red.name <- grep("pca|integrated", Reductions(sub), value = TRUE, ignore.case = TRUE)[1]
          if (!is.na(red.name)) {
            n.dims <- min(input$subset.pcs, ncol(Embeddings(sub, red.name)))
            sub <- RunUMAP(sub, reduction = red.name, dims = 1:n.dims,
                           reduction.name = "umap_subset")
          } else if (!is.na(slots$graph)) {
            sub <- RunUMAP(sub, graph = slots$graph, reduction.name = "umap_subset")
          } else {
            stop("No PCA/integrated reduction or SNN graph found for re-UMAP.")
          }

          incProgress(0.7, detail = "Done")
          active.obj(sub)
          subset.order <- explore.ordered.levels(levels(sub), input$subset.order)
          explore.update.order(session, "subset.order", subset.order)
          showNotification("Subset UMAP complete!", type = "default")
        }, error = function(e) {
          message("UMAP error: ", e$message)
          showNotification(paste("Error during UMAP:", e$message), type = "error")
        })
      })
    })

    # Reset to original data
    observeEvent(input$reset.umap, {
      obj <- shared.data()
      req(obj)
      active.obj(obj)
      selected.cell.ids(NULL)
      explore.update.order(session, "full.order", levels(obj))
      explore.update.order(session, "subset.order", levels(obj))
      updateRadioButtons(session, "display.mode", selected = "full")
    })

    # Render interactive UMAP
    output$umap.interactive <- renderPlotly({
      obj <- interactive.obj()
      slots <- detect.slots.for(obj)
      order <- if (identical(input$display.mode, "subset")) input$subset.order else input$full.order
      levels(obj) <- explore.ordered.levels(levels(obj), order)

      p <- DimPlot(obj, reduction = slots$reduction, cols = full.palette(), raster = FALSE)
      # Map cell barcodes to plotly customdata for lasso selection
      p$layers[[1]]$mapping$customdata <- ggplot2::aes(label = rownames(p$data))$label

      plotly::ggplotly(p + theme_minimal(), source = "umap.lasso") %>%
        plotly::layout(dragmode = "lasso") %>%
        plotly::event_register("plotly_selected")
    })

    # Cell stats
    output$cell.stat.box <- renderText({
      obj <- interactive.obj()
      paste0("Current Cell Count: ", ncol(obj),
             "\nReduction: ", detect.slots.for(obj)$reduction,
             if (!is.null(selected.cell.ids()))
               paste0("\nSelected: ", length(selected.cell.ids()), " cells")
             else "")
    })

    # ---- SUB-TAB 2: HIGHLIGHT VIEW ----

    # Select All button
    observeEvent(input$btn.select.all, {
      obj <- active.obj()
      req(obj)
      updateSelectizeInput(session, "select.idents",
                        choices = levels(obj), selected = levels(obj))
    })

    # Clear button
    observeEvent(input$btn.clear.all, {
      obj <- active.obj()
      req(obj)
      updateSelectizeInput(session, "select.idents",
                        choices = levels(obj), selected = character(0))
    })

    # Store the highlight plot for download
    plot.highlight <- reactive({
      req(active.obj())
      obj <- active.obj()
      slots <- detect.slots()
      idents.selected <- input$select.idents

      req(length(idents.selected) > 0)

      all.idents <- explore.ordered.levels(levels(obj), idents.selected)
      levels(obj) <- all.idents
      highlighted <- intersect(idents.selected, all.idents)
      # Selected types keep their original color; other types stay grey.
      pal <- full.palette()
      display.pal <- setNames(rep("lightgrey", length(all.idents)), all.idents)
      for (id in idents.selected) {
        if (id %in% names(pal)) display.pal[id] <- pal[id]
      }

      split.col <- if (input$highlight.split.by == "None") NULL else input$highlight.split.by
      split.ncol <- if (is.null(split.col)) NULL else input$highlight.grid.ncol

      if (!is.null(split.col)) {
        groups <- obj[[]][[split.col]]
        obj[[split.col]] <- factor(groups, levels = explore.ordered.levels(
          groups, input$highlight.split.order
        ))
      }
      DimPlot(obj, reduction = slots$reduction, split.by = split.col, ncol = split.ncol) +
        theme_minimal() +
        scale_color_manual(values = display.pal, breaks = highlighted) +
        guides(color = guide_legend(override.aes = list(size = 3)))
    })

    output$umap.static <- renderPlot({ plot.highlight() }, res = 96)

    output$download.highlight <- downloadHandler(
      filename = function() { "umap_highlight.png" },
      content = function(file) {
        ggsave(file, plot = plot.highlight(),
               width = input$fig.highlight.w, height = input$fig.highlight.h,
               units = "in", device = "png", dpi = 600, bg = "white")
      }
    )

    # ---- SUB-TAB 3: GENE EXPRESSION ----

    # Update co-expression metadata identity choices
    observeEvent(input$coexpr.meta, {
      req(shared.data(), input$coexpr.meta != "None")
      vals <- unique(as.character(shared.data()@meta.data[[input$coexpr.meta]]))
      updateSelectInput(session, "coexpr.ident",
                        choices = c("All", vals), selected = "All")
    })

    plot.expr <- eventReactive(input$run.expr, {
      req(active.obj())
      obj <- active.obj()
      slots <- detect.slots()

      if (input$expr.mode == "single") {
        gene <- trimws(input$gene.name)
        validate(need(nchar(gene) > 0, "Please enter a gene name."))
        validate(need(gene %in% rownames(obj), paste0("Gene '", gene, "' not found.")))

        split.col <- if (input$split.by == "None") NULL else input$split.by

        if (is.null(split.col)) {
          reorder.feature.plot(obj, gene, slots$reduction)
        } else {
          # Compute shared ranges for consistent axes and color scale
          expr.vals <- GetAssayData(obj, layer = "data")[gene, ]
          expr.range <- range(expr.vals)
          umap.coords <- Embeddings(obj, reduction = slots$reduction)
          x.range <- range(umap.coords[, 1])
          y.range <- range(umap.coords[, 2])

          group.values <- obj[[]][[split.col]]
          groups <- explore.ordered.levels(group.values, input$split.order)
          validate(need(length(groups) > 0, "No split groups are available."))
          plot.list <- lapply(groups, function(grp) {
            cells <- colnames(obj)[which(group.values == grp)]
            reorder.feature.plot(obj, gene, slots$reduction, cells = cells) +
              scale_color_gradientn(colors = c("lightgrey", "blue"),
                                   limits = expr.range) +
              xlim(x.range) + ylim(y.range) +
              ggtitle(grp)
          })
          patchwork::wrap_plots(plot.list, ncol = input$grid.ncol) +
            patchwork::plot_layout(guides = "collect")
        }

      } else {
        gene1 <- trimws(input$gene1)
        gene2 <- trimws(input$gene2)
        validate(need(nchar(gene1) > 0 && nchar(gene2) > 0, "Please enter both gene names."))
        validate(need(gene1 %in% rownames(obj), paste0("Gene '", gene1, "' not found.")))
        validate(need(gene2 %in% rownames(obj), paste0("Gene '", gene2, "' not found.")))

        # Subset by metadata if selected
        plot.obj <- obj
        if (input$coexpr.meta != "None" && input$coexpr.ident != "All") {
          cells.keep <- colnames(obj)[obj@meta.data[[input$coexpr.meta]] == input$coexpr.ident]
          validate(need(length(cells.keep) > 0, "No cells match the selected identity."))
          plot.obj <- subset(obj, cells = cells.keep)
        }

        reorder.feature.plot(plot.obj, c(gene1, gene2), slots$reduction, blend = TRUE)
      }
    })

    output$plot.expr <- renderPlot({ plot.expr() }, res = 96)

    output$download.expr <- downloadHandler(
      filename = function() { "gene_expression.png" },
      content = function(file) {
        ggsave(file, plot = plot.expr(),
               width = input$fig.expr.w, height = input$fig.expr.h,
               units = "in", device = "png", dpi = 600, bg = "white")
      }
    )
  })
}
