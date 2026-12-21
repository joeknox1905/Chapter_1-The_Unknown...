---
title: "TO DO LIST"
author: "Joe Knox"
date: "2026-10-26"
output: html_document
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = TRUE)
```



To do:



over christmas:
Disprity workshop
ordi and ellipse plots for visualisation (note will be difference to niche plots where matrix of species in niche = ellipse), maybe also by season
test.metric function- need to test that current metrics captures spread (distance to centroid and functional specialisation) and position (fiver nearest neightbour and specialisation) and regularity (nearest neighbour distance) at the least.

when get back:
- niche ellipsoid metric, watch linear algebra stuff
run disprity metrics on range-based definition- niche ellipsoid consists of plotting effectively species 'innovation scores'- the distance away from the major axis of variation, in this case a centroid point of the ellipse rather than a line along it (or could do as a line instead?)- i..e measure their rejection away from the centroid point (the projection of the species traits along the major axis of variation within the niche)
start taxonomic mismatching if poss for running again on dufour definitions



next week and over christmas in general:
[] thesis plan- priority
[] r stats course (only self-reflection)
[] aoh map verification- priority
[] disprity workshop- priority

[] taxonomy names with mctavish and join migratory status- start this next week, 
[] run pca if have time - would be good if got this done over christmas with some preliminary dispraity metrics!


[] run disprity metrics for non-biome analysis, do dist to centroid and functional unqiueness first- will need to characterise niches based on Avoniche and migrant niches of interest, frugivory, insectivory and aquatic could be good based on literature but also look at which species are most unique and see their niches. (both residents and migrants)- plot disprity as a histrogram  for each group which is probbaly easier to interpret
[] or can do after and get from literature when have disprity as a distribution e.g. subsets of each quantile of the distribution against traits (histograms or as violin plots)
[] get niche data and assign to PCA- ask Thomas about how best to characterise niche (ellipsoid regression line thing?)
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


#n.b. use this command to bash each time to update bib file and report at the same time and clean and rebuild:  latexmk -cd -CA && latexmk -cd -pdf Initial_Thesis_Plan.tex

# later down the line will need to control for pseudoreplication- i.e. spatial autocorrelation if using modelling e.g. species from ecoregions that are more close together (1|ecoregion) for this, may be more similar in their functional uniqueness due to more similar cliamtic, habitat, soil conditions etc...



general pipeline and scripts with modularity:

# pre-processing

script 1. processing aoh-verified birdlife ranges for seasonal, monthly and yearly analysis (britain and ireland as sensitivity check with reproducible pipeline for global analysis). 
- For britain and ireland, all of yearly, monthly and sesonal analysis will first be carried out on full britain and ireland assemblage- i.e. models in later analysis will be migratory status + dufour_dist_ + eyres_status + season + range_size + (1|phylogeny) ~ species-level disprity metric (distance to other group centroid, five nearest neighbour distance or distance to niche), group level metrics will be performed as initial runs). + checks
- should create 3 files
- 1 for yearly analysis: sisid x species x range size x migratory status x eyres_status x dufour_status
- 1 for seasonal analysis: sisid x species x season x range size (will need to get species richness in each season and will use rarefaction here to account for species richness differences across seasons in disprity)
- 1 for monthly presence analysis: sisid x species x n_month_year 

script 2. defining migratory status + taxonomic mismatching from mctavish

- should create 3 files
- 1 for yearly analysis: sisid x species x range size x migratory status x eyres_status x dufour_status x phylogeny
- 1 for seasonal analysis: sisid x species x season x range size x migratory status x eyres_status x dufour_status x phylogeny
- 1 for monthly presence analysis: sisid x species x n_month_year x range size x migratory status x eyres_status x dufour_status x phylogeny


script 3. repeat processing as above for ecosystems split by biome, here the files will need to include a biome/functional group column and some sort of spatial autocorrelation reference. global analysis will cut  straight to biome analysis

models will be the same as above but no group level metrics will be run probably and spatial autocorrelation will be addded as a random effect + species and biome (and species richness per biome to rarefy, for seasonal will need seasonal x biome groups, use sumDat, group_by (species, season, richness, turn into function, then add to table function)) will be added in the core realms of: 

- terrestrial: T1 Tropical-subtropical forests biome, T2 Temperate-boreal forests and woodlands biome, T3 Shrublands and shrubby woodlands biome, T4 Savannas and grasslands biome, T5 Deserts and semi-deserts biome, T6 Polar/alpine (cryogenic) biome, T7 Intensive land-use biome.
- freshwater
 and all transition zone realms that these encompass
- marine-freshwater: F1 Rivers and streams biome, F2 Lakes biome, F3 Artificial wetlands biome (good as histroically bias towards no freshwater species and wetlands highly at risk)
- terrestrial-marine: MT1 Shorelines biome, Supralittoral coastal biome, MT3 Anthropogenic shorelines biome (highlights need for important GADM coastlines)
- terrestrial-freshwater: TF1 Palustrine wetlands biome
- marine-freshwater-terrestrial: FM1 Semi-confined transitional waters biome- this may not be that relevant as maybe cut off slightly from coastline

 relevant to terrestrial birds (will need to highlight limitation of pelagic species (those breeding on no land) in future, although island stopover sites will be included in global analysis). 

(will be extended to mammals later on, ecosystem functional groups a bit too many but could repeat on these later on).

i.e. models will be migratory status + dufour_dist_ + eyres_status + season + range_size + (1|phylogeny) + (1|species) + spatial autocorrelation + biome ~ species-level disprity metric (distance to other group centroid, five nearest neighbour distance or distance to niche)

- this should be made easy to extend to global analysis later

i.e. with eval = FALSE blocks for example processing aoh-verified ranges for seasonal, monthly and yearly analysis split by biome for the global analysis

For global analysis, yearly, seasonal, and monthly will be split by biome (21 biomes) (ecosystem functional groups could be used in a later iteration) from the global ecossytem typology (download all maps as rasters (geotiffs)). (Keith et al., 2020)
will generate the same files as above but this time for seasonal file, 8 seasons will be generated based on austral/boreal summer and winter etc (species that cross both latitudes will be included in all 8 seasons) and effect of temperate vs tropical will be added based on 10% of range in tropical threshold. 

i.e. models will be something like

#yearly analysis
migratory status + dufour_dist_ + eyres_status + range_size + (1|phylogeny) + (1|species) + spatial autocorrelation + biome + latitudinal_status  ~ species-level disprity metric (distance to other group centroid, five nearest neighbour distance or distance to niche)


#seasonal analysis (potentially with transience i.e. n_month_season filtering for n_month_season>0)
migratory status + dufour_dist_ + eyres_status + season + range_size + (1|phylogeny) + (1|species) + spatial autocorrelation + biome + latitudinal_status  ~ species-level disprity metric (distance to other group centroid, five nearest neighbour distance or distance to niche)

#transience analysis
migratory status + dufour_dist_ + eyres_status + n_month_year + range_size + (1|phylogeny) + (1|species) + spatial autocorrelation + biome + latitudinal_status  ~ species-level disprity metric (distance to other group centroid, five nearest neighbour distance or distance to niche)


here for global analysis (assuming dufour and my defintions of partial/strict/resident broadly align): 

eventually could collapse migratory status definition to: 

status_distance_type

where status is one of partial, strict migrant, strict resident
distance is one of short, long or variable (dufour, 2020)
type is one of directional, dispersive (encompasses seabird or altitudinal migration) or nomadic (eyres, 2017, although some residents may locally migratory or altitudinal, highlight in discussion)



# analyses

script 4. pca + plotting 

script 5. dispRity analysis- Britain and Ireland (yearly, seasonal and monthly) + preliminary group level metrics

script 6. disprity analysis- Britain and ireland by biome (yearly, seasonal and monthly)

script 7. disprity analysis- global by biome (yearly, seasonal and monthly)



# collaborating on projects

#pull latest update from main
git switch main && git pull

#create branch
git switch -c fix/name of branch

#add file and create pull request  (or just commit and sync on vs code)
git add folder/name of file (or just file name if not in a folder)
git commit -m "Update section"

#submit pull request on Github (although have permission to merge automatically on git hub)


