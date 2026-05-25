#--create station map
require(ggplot2);

dirPrj = rstudioapi::getActiveProject();
fn = file.path(dirPrj,"rda_ProjectSetup.RData");  
s = wtsUtilities::getObj(fn);

lst = wtsUtilities::getObj(file.path(s$dirs$SBS_Data,"rda_Step1_SBS_RawData.RData"));
dfr_stns  = lst$dfrSD_SBS |> dplyr::select(YEAR,GIS_STATION);
dfr_hauls = dplyr::bind_rows(lst$dfrHD_BSFRF_SBS |> 
                               dplyr::select(YEAR,MID_LATITUDE,MID_LONGITUDE) |> 
                               dplyr::mutate(type="BSFRF"),
                             lst$dfrHD_NMFS_SBS |> 
                               dplyr::select(YEAR,MID_LATITUDE,MID_LONGITUDE) |> 
                               dplyr::mutate(type="NMFS"));
sf_hauls = wtsGIS::createSF_points(dfr_hauls,
                                   xCol="MID_LONGITUDE",
                                   yCol="MID_LATITUDE");

grid = tcsamSurveyData::gisGetSurveyGridLayers()$grid;
crs  = sf::st_crs(grid);
bbox = wtsGIS::getStandardBBox("EBS");
bbox["xmin"] = -173;
bbox["ymax"] =   60;
land = wtsGIS::getPackagedLayer("Alaska");
bthm = wtsGIS::getPackagedLayer("ShelfBathymetry") |> 
         wtsGIS::transformCRS(crs) |> 
         sf::st_crop(bbox);
        
bmls = tcsamSurveyData::gg_GetBasemapLayers(sf_land=land,
                                            sf_bathym=bthm,
                                            final_crs=crs,
                                            bbox=bbox);
sf_stns = dfr_stns |> 
             dplyr::inner_join(grid,by=c("GIS_STATION"="STATION_ID")) |> 
             sf::st_set_geometry("geometry");
p1 = ggplot(sf_stns) + 
      bmls$land + 
      geom_sf(fill="grey") + 
      bmls$bathym + 
      geom_sf(data=grid,colour="grey",fill=NA,size=0.5) + 
      geom_sf(data=sf_hauls |> dplyr::filter(type=="BSFRF"),
              mapping=aes(colour=type,shape=type,fill=type),
              show.legend=FALSE) + 
      facet_wrap(~YEAR,nrow=2) + 
      bmls$map_scale + 
      wtsPlots::getStdTheme() + bmls$theme;

#--save objects
lstAll = list(sf_stns=sf_stns,
              sf_hauls=sf_hauls,
              bmls=bmls,
              grid=grid,
              p1=p1);
wtsUtilities::saveObj(lstAll,file.path(s$dirs$SBS_Data,"rda_step1a_SBS_StationMap.RData"));
