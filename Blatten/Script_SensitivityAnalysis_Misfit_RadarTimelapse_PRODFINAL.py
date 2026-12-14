"""
@author: jbrondex

Description:
------------
Systematic evaluation of the sensitivity tests (progressive-loading prognostic runs, FS solved, no GM flux on
lateral BC, parameterized friction over detached areas) against the time-lapse velocities
(horizontal surface velocity at 4 points, 27 May 14:00 -> 28 May 12:45 UTC, 25-310 m/d).

Metric = misfit IN TIME rather than in velocity (i.e. the horizontal distance between the modelled curve and each
observation on a u(t) plot, which is what is assessed by eye):
    for each time-lapse observation (t_obs_i, u_obs_i), t_mod(u_obs_i) is the first time at which the modelled
    velocity at the same point reaches u_obs_i (log-linear interpolation between model outputs), and
        dt_i = t_mod(u_obs_i) - t_obs_i      [h]   (> 0: model too late, < 0: model too early)
    - dt_mean : mean of dt_i  -> global time shift of the acceleration. Since the timing of the loading in the model
                is arbitrary (loads added at midnight), it can be tolerated up to DT_MEAN_MAX_H
    - dt_std  : std of dt_i   -> SHAPE of the acceleration (independent of any global time shift)
    The time-lapse points used are given by TL_POINTS_FOR_METRIC (all observations pooled).
    If the model never reaches some observed velocities (too slow, or run stopped), dt is undefined for them:
    statistics are computed on the reached ones and the run is flagged.
A parameter set is 'acceptable' if all observed velocities are reached, |dt_mean| <= DT_MEAN_MAX_H and
dt_std <= DT_STD_MAX_H.

The radar data (front velocity) are NOT used in the selection (initial state, timing and distribution of the
loading are known to be wrong in the model). For information only, the CSV contains radar_ratio
(mean modelled / mean observed front velocity) and radar_corr (correlation between modelled and observed series).

Two steps:
    1) EXTRACTION (slow: reads the big __bed.dat files): for each simulation, the model time series needed
       (front velocity in radar LOS + surface velocity at the 4 time-lapse points) are saved in CACHE_DIR.
       Already cached simulations are skipped (set FORCE_EXTRACTION = True to redo them).
    2) METRICS + FIGURES (fast): computed from the cache only. Metrics are saved as CSV.

Figure 1 (Fig_SensitivityAnalysis_Misfit): one row per As, one column per metric (dt_mean, dt_std).
x axis: C, y axis: (dc, h0). Acceptable parameter sets are outlined in red; runs that do not reach all observed
velocities are marked with a cross.
Figure 2 (Fig_SensitivityAnalysis_TradeOff): synthesis in the (C, dc/h0) plane. For each As: band
|dt_mean| <= DT_MEAN_MAX_H (shaded), line dt_mean = 0 (interpolated) and acceptable parameter sets (filled markers).
"""

################################################################################
# import #####
################################################################################
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import itertools

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay


################################################################################
# USER INPUTS #####
################################################################################
###Root of bettik: /bettik/brondexj when running on dahu, ~/BETTIK (sshfs mount) when running locally
BETTIK_ROOT = Path('/bettik/brondexj') if Path('/bettik/brondexj').is_dir() else Path.home() / 'BETTIK'
PATHROOT_PROD = BETTIK_ROOT / 'BlattenEventAdri/MyRateAndStateSetup_PROD_FINAL_Juin2026'
PATHROOT_SIMU = PATHROOT_PROD / '6_PRONO_PROGRESSIVELOAD_FS_NoGMLat_PARAMETERIZEDFRICTION/GlacierOut'
PATHROOT_OBS = PATHROOT_PROD / 'Obs'
###Local directory where extracted model time series and metrics are stored
CACHE_DIR = Path(__file__).resolve().parent / 'Cache_SensitivityMisfit'
PATH_FIGURES = Path(__file__).resolve().parent

###Parameter space explored
AS_VALUES = [12000, 20000, 30000]
C_VALUES = [0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21, 0.22, 0.23]
DC_H0_PAIRS = [(3, 0.1), (4, 0.2), (5, 0.3), (6, 0.4), (7, 0.5), (8, 0.6), (9, 0.7), (10, 0.8)]  ###(dc [m], h0 [m])
###Fixed simulation settings
START_DAY, STOPLOAD_DAY, STOP_DAY = 16, 23, 31  ###days of May 2025
TIMESTEP = 0.01 / 365  ###time step size IN YEARS

###Extraction options
FORCE_EXTRACTION = False  ###True: re-read the .dat files even if already in cache
N_WORKERS = 10             ###parallel reads (locally I/O bound on BETTIK mount; on a dahu compute node, can be raised to the number of cores requested)

###Time-lapse times are given in UTC, whereas the time axis (radar, collapse time, model by convention) is local time (CEST = UTC+2)
TIMELAPSE_SHIFT_HOURS = 2.0

###Time-lapse points (ids among 1, 2, 3, 4) used to compute the time misfit
TL_POINTS_FOR_METRIC = [1, 2, 3, 4]
###Acceptability thresholds [h]
DT_MEAN_MAX_H = 6.0  ###tolerated global time shift (timing of loading in the model is arbitrary)
DT_STD_MAX_H = 5.0    ###tolerated spread of time misfits (shape of the acceleration); ~3-4 h already comes from scatter in the observations

###Synthesis (trade-off) figure
COLORS_AS = ['#1b9e77', '#d95f02', '#7570b3']  ###one color per value of AS_VALUES
###Optional ranges of realistic values (None: no shading). Values outside are greyed out, e.g. (0.1, 0.4)
REALISTIC_C_RANGE = None
REALISTIC_DC_RANGE = None  ###[m]

###Fixed data
RADAR_POSITION = np.array([2628689, 1141335, 1794])  ##xradar, yradar, zradar
LAST_RELIABLE_RADAR = pd.Timestamp("2025-05-25 06:00")  ###Radar data not reliable after 6 am on 25 May 25
POINTS_TIMELAPSE = np.array([[2630784, 1139171], [2630758, 1139194], [2630712, 1139233], [2630681, 1139269]])
BC_FRONT, BC_TOP = 2, 4
###Columns read in the .dat files (index in file -> name)
USECOLS = {0: 'Timestep', 2: 'BC', 3: 'NodeNumber', 4: 'X', 5: 'Y', 6: 'Z', 16: 'u', 17: 'v', 18: 'w'}


################################################################################
# FUNCTIONS #####
################################################################################
def fmt_noDot(x):
    """0.3 -> '03', 0.25 -> '025', 0.2 -> '02' (convention used for C and h0 in file names)."""
    s = f"{x:.6f}".rstrip('0').rstrip('.')
    return s.replace('.', '')


def sim_name(C, dc, h0, As):
    return f"MyBirch_C{fmt_noDot(C)}_dc{int(dc)}m_h0{fmt_noDot(h0)}m_As{int(As)}"


def build_filename(C, dc, h0, As):
    return f"{sim_name(C, dc, h0, As)}_Start{START_DAY}May_StopLoad{STOPLOAD_DAY}May_Stop{STOP_DAY}May__bed.dat"


def cache_path(C, dc, h0, As):
    return CACHE_DIR / f"{sim_name(C, dc, h0, As)}_series.csv"


def extract_simulation(params):
    """Read one __bed.dat file and save model time series (m/d) in cache:
    columns Date, front_radar, tl1, tl2, tl3, tl4."""
    C, dc, h0, As = params
    out_path = cache_path(C, dc, h0, As)
    if out_path.exists() and not FORCE_EXTRACTION:
        return f"cached   {out_path.name}"
    filepath = PATHROOT_SIMU / build_filename(C, dc, h0, As)
    if not filepath.exists():
        return f"MISSING  {filepath.name}"
    df = pd.read_csv(filepath, header=None, sep=r'\s+', usecols=list(USECOLS), engine='c')
    df = df.rename(columns=USECOLS)
    df = df[df['BC'].isin([BC_FRONT, BC_TOP])]
    t0 = pd.Timestamp(f"2025-05-{START_DAY} 00:00")
    df['Date'] = t0 + pd.to_timedelta(TIMESTEP * df['Timestep'] * 365, unit='D')

    ####FRONT VELOCITY PROJECTED ON RADAR LINE OF SIGHT (mean over front nodes)
    front = df[df['BC'] == BC_FRONT]
    d = front[['X', 'Y', 'Z']].values - RADAR_POSITION
    proj = np.einsum('ij,ij->i', front[['u', 'v', 'w']].values, d) / np.linalg.norm(d, axis=1)
    series = pd.DataFrame({'front_radar': pd.Series(proj, index=front['Date']).groupby(level=0).mean().abs() / 365})

    ####HORIZONTAL SURFACE VELOCITY INTERPOLATED AT TIME-LAPSE POINTS
    ###Top nodes do not move horizontally: triangulation is built once (nodes sorted by NodeNumber)
    top = df[df['BC'] == BC_TOP].sort_values(['Date', 'NodeNumber'])
    tri = None
    rows = {}
    for t, group in top.groupby('Date'):
        if tri is None or tri.npoints != len(group):
            tri = Delaunay(group[['X', 'Y']].values)
        uv = LinearNDInterpolator(tri, group[['u', 'v']].values)(POINTS_TIMELAPSE)
        rows[t] = np.hypot(uv[:, 0], uv[:, 1]) / 365  ### m/day
    tl = pd.DataFrame.from_dict(rows, orient='index', columns=[f'tl{i}' for i in range(1, len(POINTS_TIMELAPSE) + 1)])
    series = series.join(tl, how='outer')
    series.index.name = 'Date'
    series.to_csv(out_path)
    return f"done     {out_path.name}"


def load_observations():
    ######## Radar Data (BEWARE: in mm/day) #########
    col_radar = ['Time', 'Fullfront_6h', 'Middlefront_6h', 'Upperfront_6h', 'Fullfront_24h', 'Middlefront_24h',
                 'Upperfront_24h', 'Fullfront_RWB', 'Middlefront_RWB', 'Upperfront_RWB', 'FullMean']
    radar = pd.read_csv(PATHROOT_OBS.joinpath('glacier_front_RadarData_mmperday.csv'), header=0, names=col_radar)
    radar['Date'] = pd.to_datetime(radar['Time'], format="%d.%m.%y %H:%M")
    radar = radar[radar['Date'] < LAST_RELIABLE_RADAR].copy()
    methods = radar[['Fullfront_6h', 'Fullfront_24h', 'Fullfront_RWB']].abs() / 1000  ### m/day
    radar['u_obs'] = methods.mean(axis=1, skipna=True)
    radar = radar.dropna(subset=['u_obs'])

    ####### TimeLapse Velocities ####
    col_tl = ['X0', 'Y0', 't0', 't1', 'u_obs', 'sigma']
    tl = pd.read_csv(PATHROOT_OBS.joinpath('VelocitiesFromTimelapse.csv'), header=0, names=col_tl)
    shift = pd.Timedelta(hours=TIMELAPSE_SHIFT_HOURS)
    for c in ['t0', 't1']:
        tl[c] = pd.to_datetime(tl[c], utc=True).dt.tz_localize(None) + shift
    tl['t_mid'] = tl['t0'] + (tl['t1'] - tl['t0']) / 2
    tl['Point_id'] = 0
    for pid, (X, Y) in enumerate(POINTS_TIMELAPSE, start=1):
        tl.loc[(tl['X0'] == X) & (tl['Y0'] == Y), 'Point_id'] = pid
    return radar, tl


def to_hours(dates, ref):
    return (pd.to_datetime(dates) - ref) / pd.Timedelta(hours=1)


def time_to_reach(t_hours, u, u_target):
    """First time (hours) at which u reaches u_target (interpolation linear in log(u)), NaN if never."""
    t_hours, u = np.asarray(t_hours, float), np.asarray(u, float)
    ok = np.isfinite(u) & (u > 0)
    t_hours, u = t_hours[ok], u[ok]
    above = np.nonzero(u >= u_target)[0]
    if len(above) == 0:
        return np.nan
    k = above[0]
    if k == 0:
        return t_hours[0]
    lu0, lu1 = np.log(u[k - 1]), np.log(u[k])
    return t_hours[k - 1] + (np.log(u_target) - lu0) * (t_hours[k] - t_hours[k - 1]) / (lu1 - lu0)


def compute_metrics(series, radar, tl, ref):
    """Time misfits of one simulation (series = cached model time series)."""
    t_mod = to_hours(series.index, ref).values
    res = {'end_of_run': series.index.max()}

    ###Time-lapse: time at which the model reaches each observed velocity
    dt_all = []
    for pid in TL_POINTS_FOR_METRIC:
        obs = tl[tl['Point_id'] == pid]
        t_obs = to_hours(obs['t_mid'], ref).values
        dt = np.array([time_to_reach(t_mod, series[f'tl{pid}'].values, u) for u in obs['u_obs'].values]) - t_obs
        res[f'dt_mean_pt{pid}'] = np.nanmean(dt) if np.isfinite(dt).any() else np.nan
        dt_all.append(dt)
    dt_all = np.concatenate(dt_all)
    reached = np.isfinite(dt_all)
    res['n_reached'] = int(reached.sum())
    res['n_obs'] = len(dt_all)
    res['reached_all'] = bool(reached.all())
    ###Run stopped (numerical crash) before the end of the time-lapse observations without reaching them all.
    ###Otherwise, a run that does not reach all observed velocities is simply too late / too slow.
    t_last_obs = tl[tl['Point_id'].isin(TL_POINTS_FOR_METRIC)]['t_mid'].max()
    res['crashed'] = bool((not reached.all()) and series.index.max() < t_last_obs)
    if reached.any():
        res['dt_mean'] = dt_all[reached].mean()
        res['dt_std'] = dt_all[reached].std()
    else:
        res['dt_mean'] = res['dt_std'] = np.nan

    ###Radar (information only, not used for selection)
    t_obs = to_hours(radar['Date'], ref).values
    valid = t_obs <= t_mod.max()
    if valid.sum() > 1:
        m = np.interp(t_obs[valid], t_mod, series['front_radar'].values)
        o = radar['u_obs'].values[valid]
        res['radar_ratio'] = m.mean() / o.mean()
        res['radar_corr'] = np.corrcoef(m, o)[0, 1]
    return res


def plot_heatmap(ax, grid, norm, cmap, flags_incomplete, flags_ok, fmt):
    """grid: 2D array (n_dc x n_C). Categorical axes."""
    im = ax.pcolormesh(np.arange(len(C_VALUES) + 1), np.arange(len(DC_H0_PAIRS) + 1), grid,
                       norm=norm, cmap=cmap, edgecolors='white', linewidth=0.5)
    for (i, j), val in np.ndenumerate(grid):
        if flags_incomplete[i, j]:
            ax.plot(j + 0.5, i + 0.5, marker='x', color='k', markersize=22, mew=1.5, alpha=0.6)
        if not np.isnan(val):
            r, g, b, _ = plt.get_cmap(cmap)(norm(val))
            ax.text(j + 0.5, i + 0.5, fmt(val), ha='center', va='center', fontsize=9,
                    color='white' if 0.299 * r + 0.587 * g + 0.114 * b < 0.5 else 'black')
        if flags_ok[i, j]:
            ax.add_patch(Rectangle((j + 0.04, i + 0.04), 0.92, 0.92, fill=False, edgecolor='red', linewidth=2.5))
    ax.set_xticks(np.arange(len(C_VALUES)) + 0.5)
    ax.set_xticklabels([f"{c:g}" for c in C_VALUES])
    ax.set_yticks(np.arange(len(DC_H0_PAIRS)) + 0.5)
    ax.set_yticklabels([f"{dc:g} / {h0:g}" for dc, h0 in DC_H0_PAIRS])
    ax.set_aspect('equal')
    return im


def plot_synthesis(Df_Metrics):
    """Trade-off figure in the (C, dc/h0) plane: for each As, band |dt_mean| <= DT_MEAN_MAX_H (shaded),
    line dt_mean = 0 (interpolated between simulated parameter sets) and acceptable runs (filled markers)."""
    fig, ax = plt.subplots(figsize=(14, 8), constrained_layout=True)
    Cg, DCg = np.meshgrid(C_VALUES, [dc for dc, _ in DC_H0_PAIRS])
    n_as = len(AS_VALUES)
    dx = 0.0  ###horizontal offset of markers per As (set e.g. 0.12*(C_VALUES[1]-C_VALUES[0]) if markers of different As overlap)
    handles = []
    for k, (As, col) in enumerate(zip(AS_VALUES, COLORS_AS)):
        df_as = Df_Metrics[Df_Metrics['As'] == As]
        grid = np.full(Cg.shape, np.nan)
        crashed_pts = []
        for _, r in df_as.iterrows():
            if 'reached_all' not in r or pd.isna(r['reached_all']):
                continue  ###missing simulation
            i = [n for n, (dc, h0) in enumerate(DC_H0_PAIRS) if dc == r['dc'] and h0 == r['h0']][0]
            j = [n for n, c in enumerate(C_VALUES) if np.isclose(c, r['C'])][0]
            if bool(r['reached_all']):
                grid[i, j] = r['dt_mean']
            elif bool(r['crashed']):
                crashed_pts.append((r['C'], r['dc']))  ###no information: left blank
            else:
                ###never reaches some observed velocities before the end of the run: too late (outside the band)
                grid[i, j] = max(r['dt_mean'] if pd.notna(r['dt_mean']) else 0.0, 3 * DT_MEAN_MAX_H)
        grid_m = np.ma.masked_invalid(grid)
        if grid_m.count() >= 3:
            ax.contourf(Cg, DCg, grid_m, levels=[-DT_MEAN_MAX_H, DT_MEAN_MAX_H], colors=[col], alpha=0.25)
            ax.contour(Cg, DCg, grid_m, levels=[0.0], colors=[col], linewidths=2.5)
        ok = df_as[df_as['acceptable'].fillna(False).astype(bool)]
        ax.scatter(ok['C'] + (k - (n_as - 1) / 2) * dx, ok['dc'], s=120, color=col, edgecolor='k', zorder=5)
        if crashed_pts:
            cx, cy = zip(*crashed_pts)
            ax.scatter(np.array(cx) + (k - (n_as - 1) / 2) * dx, cy, marker='x', s=90, color=col, linewidths=2.5, zorder=5)
        handles.append(Line2D([], [], color=col, linewidth=2.5, marker='o', markersize=10, markeredgecolor='k',
                              label=rf'$A_s$ = {As} m a$^{{-1}}$ MPa$^{{-3}}$'))
    ###All simulated parameter sets
    ax.scatter(Cg.ravel(), DCg.ravel(), marker='+', color='0.5', s=40, zorder=4)
    ###Optional shading of unrealistic values
    if REALISTIC_C_RANGE is not None:
        ax.axvspan(ax.get_xlim()[0], REALISTIC_C_RANGE[0], color='0.85', zorder=0)
        ax.axvspan(REALISTIC_C_RANGE[1], ax.get_xlim()[1], color='0.85', zorder=0)
    if REALISTIC_DC_RANGE is not None:
        ax.axhspan(ax.get_ylim()[0], REALISTIC_DC_RANGE[0], color='0.85', zorder=0)
        ax.axhspan(REALISTIC_DC_RANGE[1], ax.get_ylim()[1], color='0.85', zorder=0)
    pad_c = 0.5 * (C_VALUES[1] - C_VALUES[0]) if len(C_VALUES) > 1 else 0.01
    ax.set_xlim(min(C_VALUES) - pad_c, max(C_VALUES) + pad_c)
    ax.set_ylim(DC_H0_PAIRS[0][0] - 0.5, DC_H0_PAIRS[-1][0] + 0.5)
    ax.set_xticks(C_VALUES)
    ax.set_xticklabels([f"{c:g}" for c in C_VALUES])
    ax.set_yticks([dc for dc, _ in DC_H0_PAIRS])
    ax.set_yticklabels([f"{dc:g} / {h0:g}" for dc, h0 in DC_H0_PAIRS])
    ax.set_xlabel(r'$C$', fontsize=16)
    ax.set_ylabel(r'$d_c$ / $h_0$ [m]', fontsize=16)
    ax.tick_params(labelsize=13)
    ax.grid(alpha=0.3)
    handles += [Patch(color='0.5', alpha=0.25, label=rf'|mean time shift| $\leq$ {DT_MEAN_MAX_H:g} h'),
                Line2D([], [], color='0.3', linewidth=2.5, label='mean time shift = 0'),
                Line2D([], [], color='0.5', marker='+', linestyle='none', markersize=8, label='simulated parameter set'),
                Line2D([], [], color='0.5', marker='o', linestyle='none', markersize=10, markeredgecolor='k',
                       label=rf'acceptable (also spread $\leq$ {DT_STD_MAX_H:g} h)'),
                Line2D([], [], color='0.5', marker='x', linestyle='none', markersize=9, markeredgewidth=2.5,
                       label='run crashed before observations')]
    ax.legend(handles=handles, fontsize=11, loc='upper left', bbox_to_anchor=(1.02, 1.0), framealpha=0.9)
    ax.set_title('Trade-off between friction parameters\n(fit to time-lapse surface velocities)', fontsize=15)
    return fig


################################################################################
# MAIN #####
################################################################################
if __name__ == "__main__":
    CACHE_DIR.mkdir(exist_ok=True)
    all_params = [(C, dc, h0, As) for As, C, (dc, h0) in itertools.product(AS_VALUES, C_VALUES, DC_H0_PAIRS)]

    ###~~~~~~~ STEP 1: EXTRACTION ~~~~~~~
    print(f"Extraction of {len(all_params)} simulations (cache: {CACHE_DIR})")
    with ProcessPoolExecutor(max_workers=N_WORKERS) as pool:
        for k, msg in enumerate(pool.map(extract_simulation, all_params), start=1):
            print(f"[{k:3d}/{len(all_params)}] {msg}", flush=True)

    ###~~~~~~~ STEP 2: METRICS ~~~~~~~
    Df_Radar, Df_Timelapse = load_observations()
    ref = pd.Timestamp(f"2025-05-{START_DAY} 00:00")
    rows = []
    for C, dc, h0, As in all_params:
        row = dict(As=As, C=C, dc=dc, h0=h0)
        cp = cache_path(C, dc, h0, As)
        if cp.exists():
            series = pd.read_csv(cp, index_col='Date', parse_dates=['Date'])
            row.update(compute_metrics(series, Df_Radar, Df_Timelapse, ref))
        rows.append(row)
    Df_Metrics = pd.DataFrame(rows)
    reached_all = Df_Metrics['reached_all'].fillna(False).astype(bool)
    Df_Metrics['acceptable'] = (reached_all & (Df_Metrics['dt_mean'].abs() <= DT_MEAN_MAX_H)
                                & (Df_Metrics['dt_std'] <= DT_STD_MAX_H))
    Df_Metrics.to_csv(CACHE_DIR / 'Metrics_SensitivityAnalysis.csv', index=False)
    cols_print = ['As', 'C', 'dc', 'h0', 'dt_mean', 'dt_std', 'n_reached', 'n_obs', 'radar_ratio', 'acceptable']
    print(Df_Metrics.loc[Df_Metrics['dt_mean'].abs().sort_values().index, cols_print].head(20).to_string(index=False))
    print(f"\nAcceptable parameter sets (all observed velocities reached, |dt_mean| <= {DT_MEAN_MAX_H} h, dt_std <= {DT_STD_MAX_H} h):")
    print(Df_Metrics[Df_Metrics['acceptable']][cols_print].to_string(index=False))

    ###~~~~~~~ STEP 3: FIGURE ~~~~~~~
    pts = ', '.join(str(p) for p in TL_POINTS_FOR_METRIC)
    metrics_to_plot = [
        ('dt_mean', r'Mean time shift $\overline{\delta t}$ [h]' + '\n(> 0: model too late)', 'div'),
        ('dt_std', r'Spread $\sigma_{\delta t}$ [h]' + '\n(shape of acceleration)', 'lin'),
    ]

    def to_grid(df_as, col):
        g = np.full((len(DC_H0_PAIRS), len(C_VALUES)), np.nan)
        for _, r in df_as.iterrows():
            i = [k for k, (dc, h0) in enumerate(DC_H0_PAIRS) if dc == r['dc'] and h0 == r['h0']][0]
            j = [k for k, c in enumerate(C_VALUES) if np.isclose(c, r['C'])][0]
            g[i, j] = float(r[col]) if pd.notna(r[col]) else np.nan
        return g

    fig, axes = plt.subplots(len(AS_VALUES), len(metrics_to_plot), figsize=(6 * len(metrics_to_plot), 5.2 * len(AS_VALUES)),
                             squeeze=False, constrained_layout=True)
    for m_idx, (col, name, scale) in enumerate(metrics_to_plot):
        vals = Df_Metrics[col].astype(float) if col in Df_Metrics else pd.Series(dtype=float)
        vals = vals[np.isfinite(vals)]
        if scale == 'div':
            vmax = max(np.abs(vals).max(), 1.0) if len(vals) else 1.0
            norm = Normalize(vmin=-vmax, vmax=vmax)  ###symmetric -> centered on 0
            cmap, fmt = 'RdBu_r', (lambda v: f"{v:+.1f}")
        else:
            norm = Normalize(vmin=0.0, vmax=max(vals.max(), 1.0) if len(vals) else 1.0)
            cmap, fmt = 'viridis_r', (lambda v: f"{v:.1f}")
        for a_idx, As in enumerate(AS_VALUES):
            df_as = Df_Metrics[Df_Metrics['As'] == As]
            ax = axes[a_idx, m_idx]
            grid = to_grid(df_as, col)
            not_reached = ~to_grid(df_as.assign(c=df_as['reached_all'].fillna(False).astype(float)), 'c').astype(bool)
            ok = to_grid(df_as.assign(a=df_as['acceptable'].astype(float)), 'a') == 1
            im = plot_heatmap(ax, grid, norm, cmap, not_reached, ok, fmt)
            if a_idx == 0:
                ax.set_title(name, fontsize=14)
            if m_idx == 0:
                ax.set_ylabel(rf"$A_s$ = {As} m a$^{{-1}}$ MPa$^{{-3}}$" + "\n" + r"$d_c$ / $h_0$ [m]", fontsize=12)
            if a_idx == len(AS_VALUES) - 1:
                ax.set_xlabel(r'$C$', fontsize=12)
        fig.colorbar(im, ax=list(axes[:, m_idx]), shrink=0.6, orientation='horizontal')
    fig.suptitle(f"Time misfit to time-lapse velocities (points {pts})  —  red frame: |mean| ≤ {DT_MEAN_MAX_H:g} h "
                 f"and spread ≤ {DT_STD_MAX_H:g} h  —  ×: some observed velocities never reached", fontsize=13)
    fig.savefig(PATH_FIGURES / 'Fig_SensitivityAnalysis_Misfit.png', dpi=200)

    ###~~~~~~~ STEP 4: SYNTHESIS (TRADE-OFF) FIGURE ~~~~~~~
    fig_syn = plot_synthesis(Df_Metrics)
    fig_syn.savefig(PATH_FIGURES / 'Fig_SensitivityAnalysis_TradeOff.png', dpi=200)
    fig_syn.savefig(PATH_FIGURES / 'Fig_SensitivityAnalysis_TradeOff.pdf')
    if plt.get_backend().lower() != 'agg':  ###no display (e.g. on dahu): figure is only saved
        plt.show()
