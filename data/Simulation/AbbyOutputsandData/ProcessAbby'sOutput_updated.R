library(coda)
library(postpack)
library(strex)
library(tidyverse)
library(beepr)
library(here)


#TODO 2025: update output here with OCT 2024 - DONE
`out-IPMocc-Oct2024-chain1` <- readRDS(here("data/Simulation/AbbyOutputsandData/out-IPMocc-Oct2024-chain1.RDS"))
`out-IPMocc-Oct2024-chain2` <- readRDS(here("data/Simulation/AbbyOutputsandData/out-IPMocc-Oct2024-chain2.RDS"))
`out-IPMocc-Oct2024-chain3` <- readRDS(here("data/Simulation/AbbyOutputsandData/out-IPMocc-Oct2024-chain3.RDS"))

out <- list(chain1 =`out-IPMocc-Oct2024-chain1` %>% as.mcmc(), 
            chain2 =`out-IPMocc-Oct2024-chain1` %>% as.mcmc(),
            chain3 = `out-IPMocc-Oct2024-chain1` %>% as.mcmc()
) %>% 
  as.mcmc.list()


nb <- dim(out$chain1)[1]/2
out_wburnin <- lapply(out, function(x) x[(nrow(x)-nb+1):nrow(x), ] %>% as.mcmc()) %>% 
  as.mcmc.list()
out_wburnin_thinned <- post_thin(out_wburnin, keep_iters = 15000) #nb/5 for abby's

rm(list=c("out-IPMocc-Oct2024-chain1", "out-IPMocc-Oct2024-chain2",
          "out-IPMocc-Oct2024-chain3", "nb","out_wburnin","out"))

saveRDS(out_wburnin_thinned, here("data/Simulation/AbbyOutputsandData/out_withburnin_thinned.RData"))
