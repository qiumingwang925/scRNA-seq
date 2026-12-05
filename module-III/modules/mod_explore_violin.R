## ABOUTME: Violin plot module for gene expression across cell types and metadata groups.
## ABOUTME: Supports single/stacked genes, split.by metadata, and figure download.

mod.explore.violin.ui <- function(id) {
  ns <- NS(id)
  tabPanel("Violin Plot",
    sidebarLayout(
      sidebarPanel(width = 4,
        explore.filter.input(ns("select.idents"), "Cell Types (select or drag to reorder)"),
        fluidRow(
          column(6, actionButton(ns("btn.select.all"), "Select All",
                                 class = "btn-info", style = "width:100%")),
          column(6, actionButton(ns("btn.clear.all"), "Clear",
                                 class = "btn-default", style = "width:100%"))
        ),
        hr(),
        textInput(ns("gene.input"), "Gene(s) (comma-separated)",
                  placeholder = "e.g. Cd68, Cx3cr1, Ccr2"),
        checkboxInput(ns("flip"), "Flip Axes", value = FALSE),
        checkboxInput(ns("stack"), "Stack Genes", value = FALSE),
        selectInput(ns("split.by"), "Split By (optional):",
                    choices = c("None"), selected = "None"),
        explore.split.order.ui(ns, "split.by", "split.order"),
        actionButton(ns("run.vln"), "Generate Violin Plot",
                     class = "btn-success", style = "width:100%"),
        hr(),
        h4("Download Figure (.png)"),
        numericInput(ns("fig.w"), "Width (inches)", value = 8, min = 2, max = 20),
        numericInput(ns("fig.h"), "Height (inches)", value = 6, min = 2, max = 20),
        downloadButton(ns("download.vln"), "Download Figure (.png)", class = "btn-success")
      ),
      mainPanel(width = 8,
        plotOutput(ns("plot.vln"), height = "800px")
        #plotOutput(ns("plot.vln"))
      )
    )
  )
}

mod.explore.violin.server <- function(id, shared.data) {
  moduleServer(id, function(input, output, session) {
    explore.bind.split.order(session, "split.order", reactive({
      sort(explore.split.levels(shared.data(), input$split.by))
    }))


    # Populate cell types and metadata on data load
    observe({
      req(shared.data())
      obj <- shared.data()
      ident.levels <- levels(obj)
      updateSelectizeInput(session, "select.idents",
                        choices = ident.levels, selected = ident.levels)
      updateSelectInput(session, "split.by",
                        choices = c("None", split.by.choices(obj)), selected = "None")
    })

    observeEvent(input$btn.select.all, {
      req(shared.data())
      updateSelectizeInput(session, "select.idents",
                        choices = levels(shared.data()),
                        selected = levels(shared.data()))
    })

    observeEvent(input$btn.clear.all, {
      req(shared.data())
      updateSelectizeInput(session, "select.idents",
                        choices = levels(shared.data()),
                        selected = character(0))
    })

    plot.vln <- eventReactive(input$run.vln, {
      req(shared.data())
      obj <- shared.data()

      # Parse genes
      genes <- trimws(unlist(strsplit(input$gene.input, ",")))
      genes <- genes[nchar(genes) > 0]
      validate(need(length(genes) > 0, "Please enter at least one gene name."))

      # Validate genes exist
      missing <- genes[!genes %in% rownames(obj)]
      validate(need(length(missing) == 0,
                    paste0("Gene(s) not found: ", paste(missing, collapse = ", "))))

      # Subset by selected cell types
      idents.selected <- input$select.idents
      validate(need(length(idents.selected) > 0, "Please select at least one cell type."))
      obj <- subset(obj, idents = idents.selected)
      levels(obj) <- explore.ordered.levels(levels(obj), idents.selected)

      split.id <- if (input$split.by == "None") NULL else input$split.by
      
      split.colors <- NULL
      if (!is.null(split.id)) {
        groups <- obj[[]][[split.id]]
        default.levels <- sort(unique(as.character(groups)))
        split.levels <- explore.ordered.levels(default.levels, input$split.order)
        validate(need(length(split.levels) > 0, "No split groups are available."))
        obj[[split.id]] <- factor(groups, levels = split.levels)
        split.colors <- setNames(scales::hue_pal()(length(default.levels)), default.levels)
        split.colors <- split.colors[split.levels]
      }

      withProgress(message = "Generating violin plot...", value = 0.5, {
        if (length(genes) == 1) {
          p <- VlnPlot(obj, features = genes, 
                       split.by = split.id, cols = split.colors)
        } else {
          p <- VlnPlot(obj, features = genes, stack = input$stack,
                       flip = input$flip, split.by = split.id, cols = split.colors)
        }
        if (!is.null(split.colors)) {
          p <- suppressMessages(p & scale_fill_manual(
            values = split.colors, breaks = names(split.colors)
          ))
        }
        incProgress(0.5, detail = "Done")
        p
      })
    })

    output$plot.vln <- renderPlot({ plot.vln() }, res = 96)

    output$download.vln <- downloadHandler(
      filename = function() { "violin_plot.png" },
      content = function(file) {
        ggsave(file, plot = plot.vln(),
               width = input$fig.w, height = input$fig.h,
               units = "in", device = "png", dpi = 600, bg = "white")
      }
    )
  })
}
