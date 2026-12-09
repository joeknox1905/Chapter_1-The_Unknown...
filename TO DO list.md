---
title: "TO DO LIST"
author: "Joe Knox"
date: "2026-10-26"
output: html_document
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = TRUE)
```

Chapter 1:


To do:

[] r stats
[] run assemblage pipeline- need to do phenology and aoh maps
[] run pca without ecoregions on final number (will join biomes later on when go global) - taxonomy matching with mctavish- will need to change eyres ioc names to birdlife so can run against mctavish to retain birdlife 10 to clements mismatch
[] complete thesis plan- will need to create some figures
[] run disprity metrics
[] taxonomic mismatching- birdlife v8 to v10 using mctavish from Rob, use sisid from birdlife metadata to identify which species the birdlife names refer to in cases of many birdlife to one taxonomy matches- also then plot PCAs by phylogeny?
[] thesis plan figure
[] Work on report- need to cite second paragraph (stewart et al etc) and make sure that it reads ok and that you have cites actual studies and what they have found so far.
[] help caleb with workshop
[] get raw traits and then plot correlations of each trait (extract family if want to do PGLS for raw trait correlations, but can also do after have got result from first anlysis about distributions to look at trait correlations once find distribuiton from reisdent/migrant centroid)- or can do after and get from literature when have disprity as a distribution e.g. subsets of each quantile of the distribution against traits (histograms or as violin plots)
[] start analyses
[] run models of migratory status against species-level disprity metrics with PGLS (brms package, glm)


[]put unit tests in seperate script and simplify fdisprity fucntion scripts to just functions
[] what traits/things explain the difference among migrants/residents in traitspace if there is any- transience (monthly analysis)/ diet/forgaing niche (avoniche)- do literature search to explore possible seasonal effects.- plot migratory status against each trait - could then do linear regression and PGLS
[] Update README
[] migration analysis as ecoregional present year-round vs not status (not taking account of transienece)- disprity (distance between centroids, sum of variance (Guillerme, 2018) or nestedness (controls for group simply being a redundant subset of the residents/annual traitspace)/turnover (beta diversity with betapart e.g. Oliveria et al., 2023, or beta.temp- seasonal overlap; but would want to do with ellipsoid not convex hulls?) or summed kernel contribution of status for each migrant grouped within the annual/seasonal/monthly (maybe omit monthly?) trait space.
[] migration as a monthly status (scale)
[] migratory distance analysis
[] dietary analysis- migratory status by diet type i.e. models/ plot overlap
[] other continents- need to change seasons again!
[] activity period collation


#n.b. use this command to bash each time to update bib file and report at the same time latexmk -pdf Initial_Thesis_Plan.tex

# later down the line will need to control for pseudoreplication- i.e. spatial autocorrelation if using modelling e.g. species from ecoregions that are more close together (1|ecoregion) for this, may be more similar in their functional uniqueness due to more similar cliamtic, habitat, soil conditions etc...

#general pipeline:

#run aoh maps
#get assemblages
#plot preliminary trait correlations- migratory status vs each trait- PGLS?- ask Thomas
#run PCA with HWI and without, assess differences- but likely leave in HWI as highly predictice of migratory status (i.e. dispersal ability). If not need to leave wing length and body mass as central to variance in many niches.- i.e. wing length verty important for terrestrial birds.
#plot ordi plots and ellipse plots to assess general overlap
#run yearly disprity analysis
#get preliminary results (centroid dists, nestedness vs turnover, plot box plots)
#get disprity as a distribution with bootstrapping (plotting each analysis)- look at which species occupy extremes away from centroid of residents and which are fucntionally unique - what traits/diet types/foraging niches do they tend to represent- gives a more focused idea
#run models of migratory status against functional irreplaceability (specialization x uniqueness)
#repeat for seasonal and monthly analyses
#repeat for other regions


