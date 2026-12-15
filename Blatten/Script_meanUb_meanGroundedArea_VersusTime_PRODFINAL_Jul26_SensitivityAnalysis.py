"""
@author: jbrondex

Description:
------------
Generic sensitivity analysis of the progressive-loading prognostic runs (FS solved, no GM flux on lateral BC,
parameterized friction) to the friction / cavitation parameters C, dc, h0 and As.

Any number of simulations can be compared: simply add/remove entries in the SIMULATIONS list below.
For each simulation, the output file name is rebuilt from its parameters following the convention
    MyBirch_C{C}_dc{dc}m_h0{h0}m_As{As}_Start{start}May_StopLoad{stopload}May_Stop{stop}May__bed.dat
e.g. C=0.29, dc=5, h0=0.3, As=37000 -> MyBirch_C029_dc5m_h003m_As37000_Start16May_StopLoad23May_Stop31May__bed.dat
A 'filename' key can be given to bypass this convention for files that do not follow it.
A 'simu_dir' key gives the name of the setup directory (in PATHROOT_PROD) where the file is searched (in its
GlacierOut/ subdirectory); default: DEFAULT_SIMU_DIR. A 'suffix' key adds a suffix before '__bed.dat' (e.g. '_Lg').

Figures produced:
    Fig 1 : mean basal velocity <ub> vs time (+ radar)
    Fig 2 : horizontal surface velocity at the 4 time-lapse points (one panel per point) vs observations
    Fig 3 : mean front velocity projected in radar line-of-sight vs radar
    Fig 4 : fraction of grounded area vs time
    Fig 5 : surface velocity at selected time-lapse point(s) + front velocity vs observations
    Fig 6 : cumulated ice outflow through the front (BC 2) vs time (from the _masscons.dat file written by SaveScalars).
            Black dot: time at which the cumulated outflow equals the initial ice volume of the domain (whole glacier gone)
"""

################################################################################
# import #####
################################################################################
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D
from scipy.interpolate import LinearNDInterpolator


################################################################################
# USER INPUTS #####
################################################################################
###Directory containing the simulation outputs: PATHROOT_PROD / <simu_dir> / GlacierOut
PATHROOT_PROD = Path('/home/brondexj/BETTIK/BlattenEventAdri/MyRateAndStateSetup_PROD_FINAL_Juin2026')
DEFAULT_SIMU_DIR = '6_PRONO_PROGRESSIVELOAD_FS_NoGMLat_PARAMETERIZEDFRICTION'  ###used when 'simu_dir' is not given
PATHROOT_SIMU = PATHROOT_PROD / DEFAULT_SIMU_DIR / 'GlacierOut'
PATHROOT_OBS = Path('/home/brondexj/BETTIK/BlattenEventAdri/MyRateAndStateSetup_PROD_FINAL_Juin2026/Obs/')

###Default values: used for any key not given in a simulation entry
DEFAULTS = dict(
    C=0.2,          # friction coefficient [-]
    dc=5.0,         # [m]
    h0=0.3,         # [m]
    As=30000,       # [m a-1 MPa-3]
    start_day=16,   # day of May 2025 at which the simu starts
    stopload_day=23,  # last day of loading (May 2025)
    stop_day=31,    # day of May 2025 at which the simu stops
    timestep=0.01 / 365,  # time step size IN YEARS
    suffix='',      # suffix of the file name before '__bed.dat' (e.g. '_Lg')
)

###List of simulations to compare. Only the keys that differ from DEFAULTS need to be given.
###Optional keys: 'label' (legend entry, otherwise built automatically from the parameters that vary),
###               'color', 'linewidth', 'filename' (overrides the file name convention),
###               'simu_dir' (name of the setup directory in PATHROOT_PROD, default DEFAULT_SIMU_DIR),
###               'pathroot' (full path of the directory containing the file, overrides 'simu_dir').
###e.g. same simu in two setups:
###    dict(C=0.16, dc=10.0, h0=0.8, As=20000),
###    dict(C=0.16, dc=10.0, h0=0.8, As=20000, simu_dir='7_PRONO_PROGRESSIVELOAD_PARAMETERIZEDFRICTION_REFSIMU_2025', suffix='_Lg'),
SIMULATIONS = [
    dict(C=0.16, dc=7.0, h0=0.5, As=12000),
    dict(C=0.21, dc=7.0, h0=0.5, As=12000),
    dict(C=0.24, dc=7.0, h0=0.5, As=12000),
    # dict(C=0.21, dc=7.0, h0=0.5, As=20000),
    # dict(C=0.19, dc=8.0, h0=0.6, As=20000),
    # dict(C=0.18, dc=9.0, h0=0.7, As=20000),
    # dict(C=0.17, dc=9.0, h0=0.7, As=20000),
    # dict(C=0.16, dc=10.0, h0=0.8, As=20000),
    # dict(C=0.2, dc=10.0, h0=0.8, As=30000),
    # dict(C=0.21, dc=9.0, h0=0.7, As=30000)    
    # dict(C=0.15),
    # dict(C=0.16),
    # dict(C=0.17),
    # dict(C=0.18),
    # dict(C=0.19),
    # dict(C=0.20)#,
    # dict(C=0.28, dc=5.0, h0=0.3, As=37000),
    # dict(label=r'Stabilization corrected$', filename='MyBirch_C016_dc10m_h008m_As20000_Start16May_StopLoad23May_Stop31May_CorrStabFS__bed.dat'),
    # dict(label=r'Stabilization uncorrected$', filename='MyBirch_C016_dc10m_h008m_As20000_Start16May_StopLoad23May_Stop31May__bed.dat')
    # dict(label='RS As=12000', filename='MyBirch_RS_C03_dc5m_tsp001d_Start16May_StopLoad23May_Stop31May_As12000__bed.dat'),
]

###Optionally add the reference simulation with no friction over detached areas
INCLUDE_NOFRICTION_REF = False
PATHROOT_SIMU_NOFRICTION = Path('/home/brondexj/BETTIK/BlattenEventAdri/MyRateAndStateSetup_PROD_FINAL_Juin2026/4_PRONO_PROGRESSIVELOAD_FS_NoGMLat/GlacierOut/')
NOFRICTION_REF = dict(
    label='No friction over detached areas ($C$ = 0.3)',
    filename='MyBirch_RS_C03_dc5m_tsp001d_Start16May_StopLoad23May_Stop31May__bed.dat',
    pathroot=PATHROOT_SIMU_NOFRICTION,
    color='grey',
    reference=True,  ###excluded from automatic legend/title/color building
)

###Plot options
SIMU_DURATION = 15   ###x-axis extent in days from the (earliest) simulation start
LINEWIDTH = 3.0
COLORMAP = 'viridis'  ###used when no 'color' is given and there are more than 10 simulations (tab10 otherwise)
YLIMS = dict(ub=(0, 40), timelapse=(0, 200), front=(0, 40), grounded=(0, 1), fig5=(0, 100), frontout=(0, 6))
###Ids of time-lapse points (among 1, 2, 3, 4) displayed in Fig 5
POINTS_TIMELAPSE_IDS_FIG5 = [3]

###BATCH MODE: if True, SIMULATIONS above is ignored. For each As and each (dc, h0), all values of BATCH_C are
###compared and Figs 3, 4 and 5 are saved (no display) in BATCH_SAVE_ROOT/Figs_SensitivityTestsDec2026_As{As}/
BATCH_MODE = False ##True
BATCH_AS = [12000, 20000, 30000]
BATCH_DC_H0 = [(5, 0.3), (6, 0.4), (7, 0.5), (8, 0.6), (9, 0.7), (10, 0.8)]
BATCH_C = [0.15, 0.16, 0.17, 0.18, 0.19, 0.20]
BATCH_SAVE_ROOT = Path('/home/brondexj/Documents/Expertises/Blatten/FiguresForDiscussions/Figures_PROD_Juillet2026')
SAVE_FIGSIZE = (19.2, 9.97)  ###inches, at SAVE_DPI -> 1920 x 997 px (same as previously saved figures)
SAVE_DPI = 100
###Saved figures: key of figure -> prefix of file name
SAVE_PREFIXES = {'fig3': 'VelocityAtFront', 'fig4': 'GroundedAreaFraction', 'fig5': 'VelocityAtTimeLapsePointsAndAtFront',
                 'fig6': 'CumulatedOutflowAtFront'}

###Fixed data
COLLAPSE_TIME = pd.Timestamp("2025-05-28 15:24")
RADAR_POSITION = np.array([2628689, 1141335, 1794])  ##xradar, yradar, zradar
LAST_RELIABLE_RADAR = pd.Timestamp("2025-05-25 06:00")  ###Radar data not reliable after 6 am on 25 May 25
###Time-lapse times are given in UTC, whereas the time axis (radar, collapse time, model by convention) is local time (CEST = UTC+2)
TIMELAPSE_SHIFT_HOURS = 2.0
POINTS_TIMELAPSE = np.array([[2630784, 1139171], [2630758, 1139194], [2630712, 1139233], [2630681, 1139269]])
COLORS_POINTS_TIMELAPSE = ['blue', 'orange', 'g', 'r', '#cc00cc']

COL_NAME = ['Timestep', 'Count', 'BC', 'NodeNumber', 'X', 'Y', 'Z', 'H', 'Normal Stress', 'theta_dagger', 'theta',
            'taub', 'nodearea', 'fx', 'fy', 'fz', 'u', 'v', 'w', 'nx', 'ny', 'nz', 'Chi', 'GM']
BC_FRONT, BC_BED, BC_TOP = 2, 3, 4

###Display names of parameters (for automatic legends/titles)
PARAM_DISPLAY = {
    'C': (r'$C$', ''),
    'dc': (r'$d_c$', ' m'),
    'h0': (r'$h_0$', ' m'),
    'As': (r'$A_s$', r' m a$^{-1}$ MPa$^{-3}$'),
    'stopload_day': ('end of loading', ' May'),
}


################################################################################
# FUNCTIONS #####
################################################################################
def fmt_noDot(x):
    """0.3 -> '03', 0.25 -> '025', 5 -> '5' (convention used for C and h0 in file names)."""
    s = f"{x:.6f}".rstrip('0').rstrip('.')
    return s.replace('.', '')


def fmt_dc(dc):
    """Convention used for dc in file names: 5 -> '5', 0.5 -> '05', 1.5 -> '1dot5'."""
    if float(dc).is_integer():
        return f"{int(dc)}"
    if dc < 1:
        return fmt_noDot(dc)
    x, y = str(dc).split('.')
    return f"{x}dot{y}"


def build_filename(p):
    return (f"MyBirch_C{fmt_noDot(p['C'])}_dc{fmt_dc(p['dc'])}m_h0{fmt_noDot(p['h0'])}m_As{int(p['As'])}"
            f"_Start{p['start_day']}May_StopLoad{p['stopload_day']}May_Stop{p['stop_day']}May{p['suffix']}__bed.dat")


def fmt_value(x):
    return f"{x:g}"


def complete_simulations(simulations):
    """Merge each simulation with DEFAULTS, build file name, label and color."""
    sims = [{**DEFAULTS, **s} for s in simulations]
    ###Reference simulations (e.g. full friction) are not used to build legends/title/colors
    param_sims = [s for s in sims if not s.get('reference', False)] or sims
    ###Parameters that differ between simulations -> shown in legend; the others -> shown in title
    varying = [k for k in PARAM_DISPLAY if len({s[k] for s in param_sims}) > 1]
    common = [k for k in PARAM_DISPLAY if k not in varying and k != 'stopload_day']
    if len(param_sims) <= 10:
        cmap_colors = plt.get_cmap('tab10').colors
    else:
        cmap_colors = plt.get_cmap(COLORMAP)(np.linspace(0, 0.95, len(param_sims)))
    ###If simulations come from different setup directories, the directory name is added to the automatic labels
    several_dirs = len({s.get('simu_dir', DEFAULT_SIMU_DIR) for s in param_sims}) > 1
    i_color = 0
    for s in sims:
        s.setdefault('pathroot', PATHROOT_PROD / s.get('simu_dir', DEFAULT_SIMU_DIR) / 'GlacierOut')
        s.setdefault('filename', build_filename(s))
        if 'color' not in s:
            s['color'] = cmap_colors[i_color % len(cmap_colors)]
            i_color += 1
        s.setdefault('linewidth', LINEWIDTH)
        if 'label' not in s:
            keys = varying if varying else ['C']
            s['label'] = ', '.join(f"{PARAM_DISPLAY[k][0]} = {fmt_value(s[k])}{PARAM_DISPLAY[k][1]}" for k in keys)
            if several_dirs and not s.get('reference', False):
                s['label'] += f" [{s.get('simu_dir', DEFAULT_SIMU_DIR)}]"
    title = ', '.join(f"{PARAM_DISPLAY[k][0]} = {fmt_value(sims[0][k])}{PARAM_DISPLAY[k][1]}" for k in common)
    return sims, title


def process_simulation(sim):
    """Load a bed .dat file and compute all time series needed for the figures."""
    filepath = Path(sim['pathroot']).joinpath(sim['filename'])
    print('Opening file:', filepath.name)
    # ###To remove later
    # import io
    # raw = filepath.read_bytes().replace(b'\x00', b'')
    # df = pd.read_csv(io.BytesIO(raw), names=COL_NAME, sep=r'\s+', on_bad_lines='skip')
    df = pd.read_csv(filepath, names=COL_NAME, sep=r'\s+')
    t0 = pd.Timestamp(f"2025-05-{sim['start_day']} 00:00")
    df['Date'] = t0 + pd.to_timedelta(sim['timestep'] * df['Timestep'] * 365, unit='D')

    front = df[df['BC'] == BC_FRONT].copy()
    bed = df[df['BC'] == BC_BED].copy()
    top = df[df['BC'] == BC_TOP].copy()
    out = {}

    ####MEAN BASAL VELOCITY: tangential part of velocity (un should be zero but there is some residual)
    un = bed['u'] * bed['nx'] + bed['v'] * bed['ny'] + bed['w'] * bed['nz']
    bed['ub'] = np.sqrt((bed['u'] - un * bed['nx']) ** 2 + (bed['v'] - un * bed['ny']) ** 2 + (bed['w'] - un * bed['nz']) ** 2)
    out['mean_ub'] = bed.groupby('Date')['ub'].mean() / 365  ### m/day

    ####GROUNDED AREA FRACTION
    total_area = bed.groupby('Date')['nodearea'].sum()
    grounded_area = bed[bed['GM'] == 1].groupby('Date')['nodearea'].sum()
    out['grounded_ratio'] = (grounded_area / total_area).fillna(0.0)

    ####FRONT VELOCITY PROJECTED ON RADAR LINE OF SIGHT
    d = front[['X', 'Y', 'Z']].values - RADAR_POSITION
    r_norm = np.linalg.norm(d, axis=1)
    front['uf_radarproj'] = np.einsum('ij,ij->i', front[['u', 'v', 'w']].values, d) / r_norm
    out['mean_uf_radar'] = front.groupby('Date')['uf_radarproj'].mean().abs() / 365  ### m/day

    ####HORIZONTAL SURFACE VELOCITY INTERPOLATED AT TIME-LAPSE POINTS
    rows = []
    for t, group in top.groupby('Date'):
        interp = LinearNDInterpolator(group[['X', 'Y']].values, group[['u', 'v']].values)
        uv = interp(POINTS_TIMELAPSE)
        for pid, (u_i, v_i) in enumerate(uv, start=1):
            rows.append({'Date': t, 'Point_id': pid, 'u_interp_norm': np.hypot(u_i, v_i) / 365})  ### m/day
    out['timelapse'] = pd.DataFrame(rows)

    ####CUMULATED ICE OUTFLOW THROUGH THE FRONT from the _masscons.dat file (SaveScalars, one line per timestep):
    ####col 1 = timestep, col 2 = volume of the (deformed) mesh [m3] (MPI sum),
    ####col 4 = convective flux of Flow Solution through BC 2 (front) [m3/a], positive OUTWARD (Elmer convention)
    ####During the collapse, the loss of volume is closely balanced by the outflow at the front. After the collapse,
    ####the outflow keeps increasing (the 2 m minimum-thickness layer is continuously refilled): not physical.
    massfile = filepath.with_name(filepath.name.replace('_bed.dat', '_masscons.dat'))
    out['front_out'], out['t_gone'], out['V0'] = None, None, None
    if massfile.is_file():
        mc = pd.read_csv(massfile, sep=r'\s+', header=None, usecols=[0, 1, 3], names=['Timestep', 'Volume', 'FluxFront'])
        dates = t0 + pd.to_timedelta(sim['timestep'] * mc['Timestep'] * 365, unit='D')
        cum_front = (mc['FluxFront'] * sim['timestep']).cumsum().values / 1e6  ### Mm3, > 0 = ice leaving the domain
        V0 = mc['Volume'].iloc[0] / 1e6  ### initial ice volume of the domain [Mm3]
        out['front_out'] = pd.Series(cum_front, index=dates)
        out['V0'] = V0
        ###First time at which the cumulated outflow reaches V0 (linear interpolation between timesteps)
        k = np.nonzero(cum_front >= V0)[0]
        if len(k) > 0 and k[0] > 0:
            k = k[0]
            frac = (V0 - cum_front[k - 1]) / (cum_front[k] - cum_front[k - 1])
            out['t_gone'] = dates.iloc[k - 1] + frac * (dates.iloc[k] - dates.iloc[k - 1])
    else:
        print(f"WARNING: masscons file not found, no front outflow for: {massfile.name}")
    return out


def load_observations():
    ######## Radar Data (BEWARE: in mm/day) #########
    col_radar = ['Time', 'Fullfront_6h', 'Middlefront_6h', 'Upperfront_6h', 'Fullfront_24h', 'Middlefront_24h',
                 'Upperfront_24h', 'Fullfront_RWB', 'Middlefront_RWB', 'Upperfront_RWB', 'FullMean']
    radar = pd.read_csv(PATHROOT_OBS.joinpath('glacier_front_RadarData_mmperday.csv'), header=0, names=col_radar)
    radar['Date'] = pd.to_datetime(radar['Time'], format="%d.%m.%y %H:%M")
    radar = radar[radar['Date'] < LAST_RELIABLE_RADAR].copy()
    ###Mean of the three processing methods (6h vs 24h vs RWB) for the full front, converted to m/day
    radar['mean_Fullfront'] = radar[['Fullfront_6h', 'Fullfront_24h', 'Fullfront_RWB']].mean(axis=1, skipna=True).abs() / 1000

    ####### TimeLapse Velocities ####
    col_tl = ['X0', 'Y0', 't0', 't1', 'horizontal_velo', 'sigma']
    tl = pd.read_csv(PATHROOT_OBS.joinpath('VelocitiesFromTimelapse.csv'), header=0, names=col_tl)
    ###Time-lapse times are given in UTC: drop tz info (model dates are tz-naive) and shift to local time
    for c in ['t0', 't1']:
        tl[c] = pd.to_datetime(tl[c], utc=True).dt.tz_localize(None) + pd.Timedelta(hours=TIMELAPSE_SHIFT_HOURS)
    tl['t_mid'] = tl['t0'] + (tl['t1'] - tl['t0']) / 2
    return radar, tl


def timelapse_obs_at_point(tl, pid):
    X, Y = POINTS_TIMELAPSE[pid - 1]
    return tl[(tl['X0'] == X) & (tl['Y0'] == Y)]


def format_time_axis(ax, t0, tf, ylim=None):
    ax.set_xlim(t0, tf)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.xaxis.set_major_locator(mdates.DayLocator(interval=2))
    ax.xaxis.set_minor_locator(mdates.DayLocator(interval=1))
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%d %b %y'))
    ax.tick_params(labelsize=20)
    ax.grid(which="major", color="black", linestyle="-", linewidth=0.9, alpha=0.6)
    ax.grid(which="minor", color="gray", linestyle="-", linewidth=0.7, alpha=0.6)
    for lab in ax.get_xticklabels():
        lab.set_rotation(30)
        lab.set_ha('right')


def add_collapse_line(ax, fontsize=22):
    ax.axvline(COLLAPSE_TIME, linestyle='--', linewidth=2.7, color='r')
    ax.text(COLLAPSE_TIME, 0.98, 'Collapse', fontsize=fontsize, color='r', rotation=90, va='top', ha='right',
            transform=ax.get_xaxis_transform())


def new_fig(ylabel, title, figsize=(15, 12)):
    fig, ax = plt.subplots(figsize=figsize, constrained_layout=True)
    ax.set_ylabel(ylabel, fontsize=26)
    ax.set_title(title, fontsize=24, weight='bold')
    return fig, ax


################################################################################
# MAIN #####
################################################################################
def make_figures(simulations, Df_Radar, Df_Timelapse):
    """Build Figs 1 to 5 for a list of simulations. Returns a dict of figures."""
    all_simulations = simulations + ([NOFRICTION_REF] if INCLUDE_NOFRICTION_REF else [])
    sims, common_title = complete_simulations(all_simulations)

    ###Process all simulations (skip missing files with a warning)
    results = []
    for sim in sims:
        try:
            results.append((sim, process_simulation(sim)))
        except FileNotFoundError:
            print(f"WARNING: file not found, simulation skipped: {sim['filename']}")
    if not results:
        raise RuntimeError("None of the requested simulations could be loaded.")

    t0 = min(pd.Timestamp(f"2025-05-{s['start_day']} 00:00") for s, _ in results)
    tf = t0 + pd.Timedelta(days=SIMU_DURATION)
    suptitle = f"Common parameters: {common_title}" if common_title else None

    ###~~~~~~~ FIG 1 : mean ub ~~~~~~~
    fig1, ax1 = new_fig(r'$\langle u_\mathrm{b} \rangle$ [m d$^{-1}$]', 'Mean basal velocity')
    ###~~~~~~~ FIG 2 : one panel per time-lapse point ~~~~~~~
    fig2, axs2 = plt.subplots(2, 2, figsize=(20, 14), constrained_layout=True, sharex=True, sharey=True)
    axs2 = axs2.ravel()
    ###~~~~~~~ FIG 3 : front velocity in radar direction ~~~~~~~
    fig3, ax3 = new_fig(r'$\langle u_\mathrm{f} \rangle$ [m d$^{-1}$]', 'Velocity at front vs radar')
    ###~~~~~~~ FIG 4 : grounded area fraction ~~~~~~~
    fig4, ax4 = new_fig('Grounded Area', 'Fraction of grounded area')
    ###~~~~~~~ FIG 5 : surface velocity at selected point(s) + front velocity ~~~~~~~
    fig5, ax5 = new_fig(r'Ice velocity [m d$^{-1}$]', common_title)
    ###~~~~~~~ FIG 6 : ice volume of the domain ~~~~~~~
    fig6, ax6 = new_fig(r'Cumulated outflow at front [$10^6$ m$^3$]', 'Cumulated ice outflow through the front')

    for sim, res in results:
        kw = dict(color=sim['color'], linewidth=sim['linewidth'])
        ax1.plot(res['mean_ub'].index, res['mean_ub'], label=sim['label'], linestyle='-', **kw)
        ax3.plot(res['mean_uf_radar'].index, res['mean_uf_radar'], label=sim['label'], linestyle='-', **kw)
        ax4.plot(res['grounded_ratio'].index, res['grounded_ratio'], label=sim['label'], linestyle='-', **kw)
        if res['front_out'] is not None:
            ax6.plot(res['front_out'].index, res['front_out'], label=sim['label'], linestyle='-', **kw)
            if res['t_gone'] is not None:
                ax6.scatter([res['t_gone']], [res['V0']], color='k', s=90, zorder=10)
        for pid, ax in enumerate(axs2, start=1):
            sub = res['timelapse'][res['timelapse']['Point_id'] == pid]
            ax.plot(sub['Date'], sub['u_interp_norm'], label=sim['label'], linestyle='-', **kw)
        for pid in POINTS_TIMELAPSE_IDS_FIG5:
            sub = res['timelapse'][res['timelapse']['Point_id'] == pid]
            ax5.plot(sub['Date'], sub['u_interp_norm'], linestyle='-', **kw)
        ax5.plot(res['mean_uf_radar'].index, res['mean_uf_radar'], linestyle='--',
                 color=sim['color'], linewidth=sim['linewidth'] * 0.8)

    ###Observations
    radar_kw = dict(color='k', linestyle='--', linewidth=LINEWIDTH * 1.6, label='Radar')
    for ax in (ax1, ax3):
        ax.plot(Df_Radar['Date'], Df_Radar['mean_Fullfront'], **radar_kw)
    for pid, ax in enumerate(axs2, start=1):
        obs = timelapse_obs_at_point(Df_Timelapse, pid)
        ax.scatter(obs['t_mid'], obs['horizontal_velo'], color='k', s=25, label='Time-lapse obs.', zorder=5)
        ax.set_title(f'Point {pid}', fontsize=22, weight='bold')
        ax.set_ylabel(r'$|u_\mathrm{s,h}|$ [m d$^{-1}$]', fontsize=20)
    ax5.plot(Df_Radar['Date'], Df_Radar['mean_Fullfront'], color='k', linestyle='--', linewidth=LINEWIDTH * 2)
    marker_colors = COLORS_POINTS_TIMELAPSE[-1:] + COLORS_POINTS_TIMELAPSE
    for pid, col in zip(POINTS_TIMELAPSE_IDS_FIG5, marker_colors):
        obs = timelapse_obs_at_point(Df_Timelapse, pid)
        ax5.scatter(obs['t_mid'], obs['horizontal_velo'], color=col, s=20, zorder=5)

    ###Axes formatting + collapse line
    format_time_axis(ax1, t0, tf, YLIMS['ub'])
    format_time_axis(ax3, t0, tf, YLIMS['front'])
    format_time_axis(ax4, t0, tf, YLIMS['grounded'])
    format_time_axis(ax5, t0, tf, YLIMS['fig5'])
    format_time_axis(ax6, t0, tf, YLIMS['frontout'])
    for ax in axs2:
        format_time_axis(ax, t0, tf, YLIMS['timelapse'])
    for ax in (ax1, ax3, ax4, ax5, ax6, *axs2):
        add_collapse_line(ax)

    ###Legends
    for ax, loc in ((ax1, 'upper left'), (ax3, 'upper left'), (ax4, 'lower left')):
        ax.legend(fontsize=18, loc=loc)
    ###Fig 6: initial ice volume (horizontal line), color legend (which simu) + marker legend
    V0s = [res['V0'] for _, res in results if res['V0'] is not None]
    if V0s:
        ax6.axhline(np.mean(V0s), color='grey', linestyle='--', linewidth=2)
    leg6 = ax6.legend(fontsize=18, loc='upper left')
    ax6.add_artist(leg6)
    ax6.legend(handles=[
        Line2D([], [], color='grey', linestyle='--', linewidth=2, label='Initial ice volume of the domain'),
        Line2D([], [], color='k', marker='o', markersize=10, linestyle='none', label='Whole initial volume evacuated'),
    ], fontsize=18, loc='center left')
    axs2[0].legend(fontsize=14, loc='upper left')
    if suptitle:
        for fig in (fig1, fig2, fig3, fig4, fig6):
            fig.suptitle(suptitle, fontsize=20)

    ###Fig 5: style legend (what) + color legend (which simu)
    style_handles = [
        Line2D([], [], color='grey', linestyle='-', linewidth=LINEWIDTH, label='Modelled velocity (surface point)'),
        Line2D([], [], color=marker_colors[0], marker='o', linestyle='none', label='Time-lapse observations (surface point)'),
        Line2D([], [], color='k', linestyle='--', linewidth=LINEWIDTH * 2, label='Radar observations (front)'),
        Line2D([], [], color='grey', linestyle='--', linewidth=LINEWIDTH * 0.8, label='Modelled front velocity'),
    ]
    sim_handles = [Line2D([], [], color=s['color'], linewidth=s['linewidth'], label=s['label']) for s, _ in results]
    leg5a = ax5.legend(handles=style_handles, fontsize=18, loc='upper left')
    ax5.add_artist(leg5a)
    ax5.legend(handles=sim_handles, fontsize=18, loc='center left')

    return dict(fig1=fig1, fig2=fig2, fig3=fig3, fig4=fig4, fig5=fig5, fig6=fig6)


if __name__ == "__main__":
    for pid in POINTS_TIMELAPSE_IDS_FIG5:
        if pid not in {1, 2, 3, 4}:
            raise ValueError(f"Invalid time-lapse point id {pid}: should be 1, 2, 3 or 4.")
    Df_Radar, Df_Timelapse = load_observations()

    if not BATCH_MODE:
        make_figures(SIMULATIONS, Df_Radar, Df_Timelapse)
        plt.show()
    else:
        for As in BATCH_AS:
            save_dir = BATCH_SAVE_ROOT / f'Figs_SensitivityTestsDec2026_As{As}'
            save_dir.mkdir(parents=True, exist_ok=True)
            for dc, h0 in BATCH_DC_H0:
                print(f"\n===== As = {As}, dc = {dc:g} m, h0 = {h0:g} m =====")
                sims = [dict(C=C, dc=dc, h0=h0, As=As) for C in BATCH_C]
                try:
                    figs = make_figures(sims, Df_Radar, Df_Timelapse)
                except RuntimeError as err:
                    print(f"WARNING: {err} -> figures not produced")
                    continue
                tag = f"As{As}_dc{dc:g}m_h{int(round(h0 * 100)):03d}cm_SensitivityToC"
                for key, prefix in SAVE_PREFIXES.items():
                    figs[key].set_size_inches(*SAVE_FIGSIZE)
                    out = save_dir / f"{prefix}_{tag}.png"
                    figs[key].savefig(out, dpi=SAVE_DPI)
                    print('Saved:', out)
                plt.close('all')
