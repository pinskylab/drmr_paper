library(bbsBayes2)
library(sf)
library(dplyr)

##--- selecting species ----

bbs_release <- 2024

if (!have_bbs_data(level = "state", release = bbs_release))
  fetch_bbs_data(level = "state", release = bbs_release)

species <- "Red-bellied Woodpecker"

s <- stratify(by = "latlong", species = species,
              release = bbs_release)

p <- prepare_data(s, min_n_routes = 1)

p$raw_data |>
  count(year, strata_name) |>
  arrange(- n)

my_dt <-
  p$raw_data |>
  filter(country_num == "840")

my_dt |>
  st_as_sf(coords = c("longitude", "latitude"),
           crs = st_crs("epsg:4326")) |>
  select(count, starts_with("n_")) |>
  st_geometry() |>
  plot()

##--- study region and grid ----

## The grid is built only once, because the environmental data were extracted for it.
grid_file <- "data/birds/shape/grid.shp"

if (!file.exists(grid_file)) {

  ## convex hull of the observations (to define study region)
  c_hull_pts <-
    my_dt |>
    st_as_sf(coords = c("longitude", "latitude"),
             crs = st_crs("epsg:4326")) |>
    st_geometry() |>
    st_union() |>
    st_convex_hull()

  ## this region will be used to crop the environmental data
  st_write(c_hull_pts, dsn = "data/birds/shape/window.shp")

  ##--- Maine Map -----

  states <-
    rnaturalearth::ne_states(
                       country = c("United States of America"),
                       returnclass = "sf",
                       spat_object = rnaturalearthhires::states10
                   ) |>
    st_transform("epsg:4326")

  states <-
    states[st_intersects(states, c_hull_pts,
                         sparse = FALSE)[, 1], ] |>
    ## st_geometry() |>
    st_simplify(dTolerance = 2000) |>
    select(iso_a2, code_local, region, name)

  states_merged <-
    states |>
    st_geometry() |>
    st_cast("POLYGON") |>
    st_union() |>
    st_make_valid() |>
    nngeo::st_remove_holes() |>
    st_simplify(dTolerance = 5000)

  ## climate: https://chelsa-climate.org/

  ##--- creating grid ----

  my_grid <- st_make_grid(x = c_hull_pts, n = c(10, 10))

  filter_grid <-
    st_within(my_grid,
              c_hull_pts,
              sparse = FALSE)

  my_grid <- st_intersection(my_grid, states_merged)

  plot(states_merged)
  plot(my_grid, col = scales::alpha(2, .2),
       add = TRUE)

  filter_grid <-
    st_intersects(my_grid,
                  states_merged,
                  sparse = FALSE)

  plot(my_grid[filter_grid[, 1], ],
       col = scales::alpha(4, .2),
       add = TRUE)

  my_grid <- my_grid[filter_grid[, 1]]

  plot(my_grid, col = scales::alpha(4, .2),
       add = TRUE)

  ##--- cells and their areas ----

  my_grid <-
    my_grid |>
    st_as_sf() |>
    mutate(id = row_number(),
           .before = x) |>
    st_cast("MULTIPOLYGON") |>
    st_cast("POLYGON") |>
    filter(st_area(x) > quantile(st_area(my_grid), .3)) |>
    mutate(id = row_number(),
           .before = x) |>
    mutate(area = units::drop_units(units::set_units(st_area(x),
                                                     "km^2")),
           .before = "x")

  st_geometry(my_grid) <- "geometry"

  rownames(my_grid) <- NULL

  my_map <- my_grid

  st_write(obj = my_map, grid_file)
}

my_map <- st_read(grid_file)

##--- counting events per cell ----

surveys <-
  s$routes_strata |>
  filter(country_num == 840) |>
  left_join(select(s$birds_strata,
                   route, rpid, year, count = species_total),
            by = c("route", "rpid", "year")) |>
  mutate(count = tidyr::replace_na(count, 0)) |>
  st_as_sf(coords = c("longitude", "latitude"),
           crs = st_crs("epsg:4326")) |>
  st_transform(st_crs(my_map))

my_grid <-
  st_join(select(my_map, id),
          select(surveys, route, year, count),
          st_contains) |>
  st_drop_geometry() |>
  filter(!is.na(year)) |>
  group_by(id, year) |>
  summarise(n_routes = n_distinct(route),
            n_obs = n_distinct(route[count > 0]),
            count = sum(count),
            .groups = "drop")

## patch-years without surveys have `n_routes = 0` and missing counts
my_grid <-
  expand.grid(id = my_map$id,
              year = 1980:2019) |>
  left_join(my_grid, by = c("id", "year")) |>
  as_tibble() |>
  mutate(n_routes = tidyr::replace_na(n_routes, 0))

my_grid <- my_grid |>
  left_join(st_drop_geometry(my_map),
            by = "id") |>
  mutate(y = count / area)

saveRDS(my_grid, "data/birds/no_env.rds")
