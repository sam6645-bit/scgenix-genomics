library(shiny)

source("global.R", local = FALSE)

source("R/helpers.R",         local = FALSE)
source("R/ui_blast.R",        local = FALSE)
source("R/ui_motif.R",        local = FALSE)
source("R/ui_coverage.R",     local = FALSE)
source("R/ui_genome.R",       local = FALSE)
source("R/server_genome.R",   local = FALSE)
source("R/server_coverage.R", local = FALSE)
source("R/server_blast.R",    local = FALSE)
source("R/server_motif.R",    local = FALSE)

source("ui.R",     local = FALSE)
source("server.R", local = FALSE)

shinyApp(ui = ui, server = server)
