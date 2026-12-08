"""ZECMIP regional diagnostic."""
import logging
from pathlib import Path
from pprint import pformat

import iris
import iris.cube
import iris.coord_categorisation
import iris.analysis
import iris.exceptions
import iris.coords

import numpy as np
import cftime
import cf_units

from esmvaltool.diag_scripts.shared import (
    group_metadata,
    run_diagnostic,
    save_data,
    save_figure,
    select_metadata,
    sorted_metadata,
)
from esmvaltool.diag_scripts.shared.plot import quickplot
import matplotlib.pyplot as plt
import iris.quickplot as qplt
import iris.plot as iplt
import matplotlib.colors as colors
import cartopy.crs as ccrs

import esmvalcore.preprocessor._time as _time
import esmvalcore.preprocessor._area as _area

import isodate, datetime, isodate.duration
from pprint import pprint
import tabulate
# from collections import namedtuple
from dataclasses import dataclass

from my_utils import fix_long_name
from colors import get_color

logger = logging.getLogger(Path(__file__).stem)


@dataclass
class DatasetChain:
    onepct: iris.cube.Cube
    brch: iris.cube.Cube
    cat: iris.cube.Cube # |None

def get_provenance_record(attributes: dict,
                          ancestor_files: list,
                          cfg: dict) -> dict:
    """Create a provenance record describing the diagnostic data and plot."""
    caption = ''
    try:
        caption = ("11-year moving average of {long_name} in {zonal_region}".format_map({**attributes, **cfg}))
    except KeyError:
        pass
    try:
        caption = ("11-year moving average of {long_name}".format_map({**attributes, **cfg}))
    except KeyError:
        pass
    

    record = {
        'caption': caption,
        'statistics': ['mean',
                       # 'diff'
                       ],
        'domains': ['global','midlat','polar','trop'],
        'plot_types': ['times',
                       'zonal'
                       ],
        'themes': ['bgchem'],
        'references': [
            'acknow_project',
        ],
        'ancestors': ancestor_files,
    }
    return record

def get_time(value, units: cf_units.Unit):
    if isinstance(value, str):
        value = max(map(float, value.replace(";", " ").split()))
    return units.num2date(value)
    
def get_branch_time_in_child(cube_child: iris.cube.Cube):
    units = cube_child.coord("time").units
    time = cube_child.attributes["branch_time_in_child"]
    if time == 0:
        return None
    return get_time(time, units)

def get_branch_time_in_parent(cube_child: iris.cube.Cube):
    units = cf_units.Unit(cube_child.attributes["parent_time_units"])
    time = cube_child.attributes["branch_time_in_parent"]
    return get_time(time, units)

def guess_branch_time(cube_child: iris.cube.Cube):
    branch_time_child  = get_branch_time_in_child(cube_child)
    branch_time_parent = get_branch_time_in_parent(cube_child)
    logger.info(f"{cube_child.attributes['source_id']} has branching time {branch_time_child=}")
    logger.info(f"{cube_child.attributes['source_id']} has branching time {branch_time_parent=}")
    
    # branch_time_in_child is 0 in MIROC
    if not branch_time_child:
        branch_time_child = branch_time_parent
        
    # MPI is has later parent than child
    # also different calendar in parents is problem
    branch_time_parent = branch_time_child
    
    # still not? GISS has both time 0. take the first time in child
    if not branch_time_child:
        branch_time_child = cube_child.coord(axis="T").units.num2date(0)
        branch_time_parent = branch_time_child

    logger.info(f"finally {branch_time_child}")
    return branch_time_child
    
def centered_window_at_time(time, period):
    halfperiod = period.totimedelta(datetime.datetime(1,1,1))*0.5
    return (time - halfperiod, time + halfperiod)

def parse_branch_plus_duration(time: str):
    period = time.lstrip("branch")
    if not period:
        return isodate.duration.Duration(0)
    return isodate.parse_duration(period)

def compute(filename_parent, filename_child, cfg):
    logger.info(f"{filename_parent=}\n{filename_child}")
    cube_parent = iris.load_cube(filename_parent)
    cube_child = iris.load_cube(filename_child)

    branch_time = guess_branch_time(cube_child)

    start_time = branch_time + parse_branch_plus_duration(cfg["start_time"])
    end_time   = branch_time + parse_branch_plus_duration(cfg["end_time"])

    if end_time <= branch_time:
        cube_child = cube_parent
    
    cube_slice_start = _time._extract_datetime( cube_parent, *centered_window_at_time( start_time, period=parse_branch_plus_duration(cfg["mean_window"]) ))
    cube_slice_end   = _time._extract_datetime( cube_child,  *centered_window_at_time( end_time,   period=parse_branch_plus_duration(cfg["mean_window"]) ))
    
    cube_slice_start = _time.climate_statistics( cube_slice_start )
    cube_slice_end   = _time.climate_statistics( cube_slice_end )
    
    cube_to_plot = cube_slice_end - cube_slice_start

    cube_to_plot.attributes["source_id"] = cube_child.attributes["source_id"]
    return cube_to_plot

def make_table(group: dict,
               cfg: dict):
    rows = []
    
    datasets_group = group_metadata(group, 'institute_cat', sort="institute_cat")
    for group_name, group in datasets_group.items():
        # logger.info(f"{group=}")
        
        parent = select_metadata(group, exp="1pctCO2")
        parent += select_metadata(group, exp="esm-1pctCO2")
        child = select_metadata(group, exp="esm-1pct-brch-1000PgC")

        cube_parent = iris.load_cube(parent[0]["filename"])
        cube_child = iris.load_cube(child [0]["filename"])

        branch_time = guess_branch_time(cube_child)
        early_time  = branch_time + parse_branch_plus_duration("-P50Y")
        late_time   = branch_time + parse_branch_plus_duration("+P50Y")

        cube_slice_early  = _time._extract_datetime( cube_parent, *centered_window_at_time( early_time,  period=parse_branch_plus_duration(cfg["mean_window"]) ))
        cube_slice_branch = _time._extract_datetime( cube_parent, *centered_window_at_time( branch_time, period=parse_branch_plus_duration(cfg["mean_window"]) ))
        cube_slice_late   = _time._extract_datetime( cube_child,  *centered_window_at_time( late_time,   period=parse_branch_plus_duration(cfg["mean_window"]) ))

        val_early = _time.climate_statistics( cube_slice_early ).data.item()
        val_branch = _time.climate_statistics( cube_slice_branch ).data.item()
        val_late = _time.climate_statistics( cube_slice_late ).data.item()

        rows += [[cube_child.attributes["source_id"],
                  val_early,
                  val_branch,
                  val_late
                  ]]
    headers = ["model",
              "value @ -50Y",
              "value @ branch",
              "value @ +50Y",
              ]
    with open(cfg['plot_dir']+"/table.txt", "w") as file:
        file.write(tabulate.tabulate(rows, headers, tablefmt="orgtbl"))
        
def plot_diagnostic(cubes, basename, provenance_record, cfg):
    """Create diagnostic data and plot it.
    cubes contains 1pctCO2 and brch experiment of one instute only
    """

    # Save the data used for the plot
    save_data(basename, provenance_record, cfg, cubes)

    for cube in cubes:
        qplt.plot(cube, label=cube.attributes["experiment_id"], zorder=10)
        if cube.attributes["experiment_id"] == "esm-1pct-brch-1000PgC":
            # units = cube.coords("time")[0].units
            branch_time = guess_branch_time(cube)
            start_time = branch_time + parse_branch_plus_duration(cfg["start_time"])
            end_time   = branch_time + parse_branch_plus_duration(cfg["end_time"])
            plt.axvline(branch_time, ls=":", color="green", zorder=1)
            plt.axvline(start_time,  ls=":", color="green", zorder=1)
            plt.axvline(end_time,    ls=":", color="green", zorder=1)
            plt.axvspan(*centered_window_at_time( branch_time, period=parse_branch_plus_duration(cfg["mean_window"])), alpha=0.1, color='green', zorder=1)
            plt.axvspan(*centered_window_at_time( start_time,  period=parse_branch_plus_duration(cfg["mean_window"])), alpha=0.1, color='green', zorder=1)
            plt.axvspan(*centered_window_at_time( end_time,    period=parse_branch_plus_duration(cfg["mean_window"])), alpha=0.1, color='green', zorder=1)
            cube_slice_end = _time._extract_datetime( cube, *centered_window_at_time( end_time, period=parse_branch_plus_duration(cfg["mean_window"]) ))
            cube_slice_end = _time.climate_statistics( cube_slice_end )
            zec50_temp = cube_slice_end.data.item()
            
    for cube in cubes:
        if cube.attributes["experiment_id"] == "1pctCO2":
            cube_slice_start = _time._extract_datetime( cube, *centered_window_at_time( branch_time, period=parse_branch_plus_duration(cfg["mean_window"]) ))
            cube_slice_start = _time.climate_statistics( cube_slice_start )
            cease_temp = cube_slice_start.data.item()
            plt.axhline(cease_temp, label="value @ cease time", ls="-", color="black", zorder=1)
            print(f"{cube.attributes['source_id']=}")
            print(f"{zec50_temp-cease_temp=}")
                
    plt.legend()
    plt.title(cubes[0].attributes["source_id"])
    
    # And save the plot
    save_figure(basename, provenance_record, cfg)

def plot_diagnostic_all(cubes, basename, attributes, cfg):
    """Create diagnostic data and plot it.
    cubes contains brch exp for all institutes
    """
    # Save the data used for the plot
    cfg["zonal_region"] = "global"
    provenance_record = get_provenance_record(attributes=attributes[0],
                                              ancestor_files=[g["filename"] for g in attributes],
                                              cfg=cfg)
    # save_data(basename, provenance_record, cfg, cubes)

    def plot(cubes, label, provenance_record):
        # ax = plt.axes()
        fig, ax = plt.subplots(figsize=(9,5))
        for cube in cubes:
            iplt.plot(cube,
                      label=cube.attributes["source_id"],
                      zorder=10,
                      color=get_color(cube.attributes["source_id"]))
            print("plot:")
            print(cube.coord("time"))
            print(f"{cube.coord('time').points[0]= }")
            print(f"{cube.coord('time').points[-1]= }")
            print(cf_units.Unit('days since 0001-1-1 00:00:00',
                                calendar='proleptic_gregorian').date2num(datetime.datetime(year=50,month=1,day=1)))
        # fifty_years = cf_units.Unit('days since 0001-1-1 00:00:00', calendar='proleptic_gregorian').date2num(datetime.datetime(year=50,month=1,day=1))
        # plt.axvline( cf_units.Unit('days since 0001-1-1 00:00:00',
        #                            calendar='proleptic_gregorian').date2num(datetime.datetime(year=50,month=1,day=1)),
                     # ls=":", color="red", zorder=1)
        print(f"{ax.get_xlim()= }")
        # ax.axvline( ax.get_xlim()[0]+fifty_years, ls=":", color="green", zorder=1)
        # ax.set_xlim(ax.get_xlim()[0], ax.get_xlim()[0]+3*fifty_years)
        # ax.set_xlim(0, 3*fifty_years)
        my_date_0 = cftime.DatetimeProlepticGregorian(0,1,1)
        my_date_50 = cftime.DatetimeProlepticGregorian(50,1,1)
        my_date_150 = cftime.DatetimeProlepticGregorian(150,1,1)
        ax.axhline(0, color='black', zorder=1)
        ax.axvline( my_date_50, ls=":", color="green", zorder=1)
        plt.axvspan(*centered_window_at_time( my_date_50, period=isodate.parse_duration("P20Y")), alpha=0.1, color='green', zorder=1)
        ax.set_xlim(my_date_0,
                    my_date_150)

        
        plt.legend()
        plt.title(cubes[0].name() )
        plt.ylabel(cubes[0].name() + " / %")
        plt.xlabel("years")
        # place a text box in upper left in axes coords
        # ax.text(0.1, 0.95, label, transform=ax.transAxes, fontsize=14,
        #         verticalalignment='top')

        ax.set_xticks([ cftime.DatetimeProlepticGregorian(year,1,1) for year in np.arange(0,150+1,25)],
                      np.arange(0,150+1,25))
        # import nc_time_axis
        # plt.gca().xaxis.set_major_formatter(nc_time_axis.CFTimeFormatter(format='%-Y', calendar="proleptic_gregorian"))
        # And save the plot
        save_figure(basename+"_"+label, provenance_record, cfg)
    
    if cubes[0].coords("zonal_region"):
            for zr in cubes[0].coord("zonal_region").points:
                zr_cubes = [cube.extract(iris.Constraint(zonal_region=zr)) for cube in cubes]
                cfg["zonal_region"] = zr
                provenance_record = get_provenance_record(attributes=attributes[0],
                                                          ancestor_files=[g["filename"] for g in attributes],
                                                          cfg=cfg)
                plot(zr_cubes, label=zr, provenance_record=provenance_record)
    else:
        plot(cubes, label="global", provenance_record=provenance_record)        
    
def add_zonal_bands(coord: iris.coords.Coord, latitude: float) -> str:
    assert coord.name() == "latitude"
    # astro_zones = {( 91,     66.57): "arctic",
    #          ( 66.57,  23.43): "northern mid latitudes",
    #          ( 23.43, -23.43): "tropical",
    #          (-23.43, -66.57): "southern mid latitudes",
    #          (-66.57, -91):    "antarctic"}
    zones = {( 91,  65): "arctic",
             ( 65,  30): "northern mid latitudes",
             ( 30, -30): "tropical",
             (-30, -50): "southern mid latitudes",
             (-50, -91): "antarctic",}

    for lat, reg in zones.items():
        if lat[0] > latitude >= lat[1]:
            return reg
    return "unknown"


def align_reference_and_shift_time(cube: iris.cube.Cube,
                                   time_unit_new: cf_units.Unit = cf_units.Unit('days since 0001-1-1 00:00:00',
                                                                                calendar='proleptic_gregorian')
                                   ):
    """ Convert the cube to new time unit and make times start at 0 of new time unit"""
    print(f"align ref: ")
    print(cube.coord('time'))

    time_unit_old = cube.coord(axis="T").units
    if time_unit_old != time_unit_new:
        cube.coord(axis="T").convert_units(time_unit_new)
    else:
        print("align: do nothing")

    return shift_time(cube, time_unit_old.num2date(0))

def shift_time(cube: iris.cube.Cube,
               new_zero: datetime.datetime = datetime.datetime.fromisoformat("2022-01-01 00:00:00")
               ):
    """Shift times of cube to make the date 'new_zero' the new zero."""

    print(f"shift time: ")
    print(cube.coord('time'))
    time_unit = cube.coord(axis="T").units
    
    offset = time_unit.date2num(new_zero)
    if offset:    
        cube.coord(axis="T").points =  cube.coord(axis="T").points - offset
        cube.coord(axis="T").bounds =  cube.coord(axis="T").bounds - offset
    else:
        print("shift time: do nothing")
        
    return cube

def remove_calendar(cube: iris.cube.Cube):
    print(cube)
    time_coord = cube.coord(axis="T")
    print(time_coord)
    time_unit = time_coord.units
    cube.coord(axis="T").units = cf_units.Unit(time_unit.cftime_unit, calendar='proleptic_gregorian')
    return cube

def process_cubes(cubes):
    for idx, cube in enumerate(cubes):
        if cube.attributes['source_id'].split(";").count("GISS-E2-1-G"):
            cube.attributes['source_id'] = "GISS-E2-1-G-CC"
        print(f"process: {cube.attributes['source_id']} {cube.attributes['experiment_id']}")
        # 1. align time coords
        branch_time = guess_branch_time(cube)
        cube = shift_time(cube, branch_time)
        cube = remove_calendar(cube)
        cube = align_reference_and_shift_time(cube)
        # print(f'{cube.coord("time").cell(0).point= }')
        # cube = shift_time(cube, cube.coord("time").cell(0).point)

        # 2. aggregated zonal (with areaweighted mean)
        try:
            if cube.coord_dims("latitude"):
                iris.coord_categorisation.add_categorised_coord(cube, "zonal_region", "latitude", add_zonal_bands)
                cube = cube.aggregated_by("zonal_region", iris.analysis.MEAN)
        except iris.exceptions.CoordinateNotFoundError:
            pass
        cubes[idx] = cube
    return cubes

def normalise_and_offset(dataset_chains: "list[DatasetChain]",
                         cfg: dict):
    for dsc in dataset_chains:
        cube_onepct = dsc.onepct
        cube_brch = dsc.brch
        cube_cat = dsc.cat

        branch_time = guess_branch_time(cube_brch)
        start_time = branch_time + parse_branch_plus_duration(cfg["start_time"])
        cube_slice_brch = _time._extract_datetime( cube_onepct,
                                                   *centered_window_at_time( branch_time,
                                                                             period=parse_branch_plus_duration(cfg["mean_window"]) )
                                                  )
        cube_slice_early = _time._extract_datetime( cube_onepct,
                                                    *centered_window_at_time( start_time,
                                                                              period=parse_branch_plus_duration(cfg["mean_window"]) )
                                                   )
        
        val_early = _time.climate_statistics( cube_slice_early ).data.item()
        val_brch = _time.climate_statistics( cube_slice_brch ).data.item()

        var_name = cube_brch.name().lower()
        
        cube_brch = cube_brch - val_brch
        cube_brch = cube_brch * (1/(val_early-val_brch)) *100

        cube_brch.units = cf_units.Unit("%")
        if var_name.count("overturning"):
            cube_brch.rename("Δ AMOC (26.5°N)")
        if var_name.count("sea_ice"):
            cube_brch.rename("Δ Arctic Summer Sea Ice Extent")
        dsc.brch = cube_brch
        
        if cube_cat:
            cube_cat = cube_cat - val_brch
            cube_cat = cube_cat * (1/(val_early-val_brch)) *100
            cube_cat.units = cf_units.Unit("%")
            if var_name.count("overturning"):
                cube_cat.rename("Δ AMOC (26.5°N)")
            if var_name.count("sea_ice"):
                cube_cat.rename("Δ Arctic Summer Sea Ice Extent")
            dsc.cat = cube_cat
    
    
def main(cfg):
    """Compute the time average for each input dataset."""
    # Get a description of the preprocessed data that we will use as input.
    input_data = cfg['input_data'].values()

    for data in input_data:
        data["institute_cat"] = ",".join(sorted(data["institute"]))
    
    # Example of how to loop over variables/datasets in alphabetical order
    variables_group = group_metadata(input_data, 'variable_group')
    for group_name, group in variables_group.items():
        logger.info("Processing variable %s", group_name)

        if cfg.get("compute") == "table":
            print(make_table(group, cfg))
        
        if cfg.get("grouping") == "onebyone":
            datasets_group = group_metadata(group, 'institute_cat', sort="institute_cat")
            dataset_chains = [] # contains for each model (1pct, brch) cubes
            for group_name, group in datasets_group.items():
                # logger.info(f"{group=}")
                
                parent = select_metadata(group, exp="1pctCO2")
                parent += select_metadata(group, exp="esm-1pctCO2")
                child = select_metadata(group, exp="esm-1pct-brch-1000PgC")
                # who know why the order is different...
                cat = select_metadata(group, exp="esm-1pct-brch-1000PgC-1pctCO2")
                cat += select_metadata(group, exp="1pctCO2-esm-1pct-brch-1000PgC")
                # logger.info(f"{pformat(parent)=}")
                # logger.info(f"{pformat(child)=}")
                
                ds_chain = DatasetChain( iris.load_cube(parent[0]['filename']),
                                         iris.load_cube(child[0]['filename']),
                                         iris.load_cube(cat[0]['filename']) if len(cat) else None
                                        )
                dataset_chains.append(ds_chain)
                
                output_basename = Path(group[0]["filename"]).stem
                output_basename = f"{cfg['start_time']}_{cfg['end_time']}_{output_basename}"
                provenance_record = get_provenance_record( attributes=group[0],
                                                           ancestor_files=[g["filename"] for g in group],
                                                           cfg=cfg)
                cubes = iris.load([g['filename'] for g in group])
                plot_diagnostic(cubes, output_basename, provenance_record=provenance_record, cfg=cfg)
        elif cfg.get("grouping") == "all":
            datasets_group = group_metadata(group, 'institute_cat', sort="institute_cat")
            dataset_chains = [] # contains for each model (1pct, brch) cubes
            for group_name, group in datasets_group.items():
                parent = select_metadata(group, exp="1pctCO2")
                parent += select_metadata(group, exp="esm-1pctCO2")
                child = select_metadata(group, exp="esm-1pct-brch-1000PgC")
                cat = select_metadata(group, exp="esm-1pct-brch-1000PgC-1pctCO2")
                cat += select_metadata(group, exp="1pctCO2-esm-1pct-brch-1000PgC")
                print(f"{cat=}")
                print(f"{group=}")

                
                ds_chain = DatasetChain( onepct=iris.load_cube(parent[0]['filename']),
                                         brch=iris.load_cube(child[0]['filename']),
                                         cat=iris.load_cube(cat[0]['filename']) if len(cat) else None
                                        )
                dataset_chains.append(ds_chain)

            normalise_and_offset(dataset_chains=dataset_chains, cfg=cfg)
            cubes = [dsc.cat for dsc in dataset_chains if dsc.cat]
            cubes = sorted(cubes, key=lambda cube: cube.attributes["source_id"])
            if len(cubes) == 0 or all(cube == None for cube in cubes):
                continue
            # cubes = iris.load([g['filename'] for g in group])
            cubes = process_cubes(cubes)
            fix_long_name(group[0], cubes[0])
            output_basename = f"{group[0]['project']}_{group[0]['variable_group']}_{group[0]['exp']}_zonal_regions"
            plot_diagnostic_all(cubes, output_basename, attributes=group, cfg=cfg)

if __name__ == '__main__':

    with run_diagnostic() as config:
        main(config)
