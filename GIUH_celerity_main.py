# -*- coding: utf-8 -*-
"""Reproduce Figures 1-4 for the GIUH celerity sensitivity manuscript.
Author: ML
"""


from pathlib import Path

import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np
import pandas as pd
import rasterio
import rasterio.plot
from matplotlib.ticker import FormatStrFormatter
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset
import matplotlib.patheffects as pe
from scipy import stats
from scipy.stats import linregress
from matplotlib.colors import LightSource
from scipy.ndimage import distance_transform_edt
from rasterio.plot import plotting_extent


def significance_stars(p):
    if p < 0.001:
        return '***'
    elif p < 0.01:
        return '**'
    elif p < 0.05:
        return '*'
    else:
        return ''

def binned_plot_sem_equal_num(df, x_var, y_var, n_bins=10, use_median=False, ax=None):
    """
    Binned plot with equal-count bins.

    Parameters
    ----------
    df : pandas.DataFrame
    x_var : str
        column name for x
    y_var : str
        column name for y
    n_bins : int
        number of bins (equal-count)
    use_median : bool
        if True, plot median instead of mean
    ax : matplotlib axis (optional)

    """
        
    data = df[[x_var, y_var]].copy()
    data['bin'] = pd.qcut(data[x_var], q=n_bins, duplicates='drop')

    grouped = data.groupby('bin', observed=False)
    # Calculate the mean or median
    if use_median:
        x_center = grouped[x_var].median()
        y_stat = grouped[y_var].median()
    else:
        x_center = grouped[x_var].mean()
        y_stat = grouped[y_var].mean()
        

    # SEM
    y_std = grouped[y_var].std()
    n = grouped[y_var].count()
    y_sem = y_std / np.sqrt(n)

    return x_center, y_stat, y_sem   

def map_single(station, var, cmap, usa, bins, label,ax,fontsize0):
    cmap = plt.get_cmap(cmap)
    usa.plot(
        ax=ax, color='lightgrey', edgecolor='black',
        linewidth=1, alpha=0.3, zorder=2
    )

    usa.plot(
        ax=ax, color='none', edgecolor='black',
        linewidth=1.5, zorder=2
    )

    # Use plotting range defined by bins
    vmin = bins[0]
    vmax = bins[-1]

    station.plot(
        column=var,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        ax=ax,
        markersize=100,
        edgecolor='black',
        linewidth=1,
        legend=False,
        zorder=3
    )

    norm = plt.Normalize(vmin=vmin, vmax=vmax)
    
    sm = mpl.cm.ScalarMappable(
        cmap=cmap,
        norm=norm
    )
    sm.set_array([])

    cbar = ax.figure.colorbar(
        sm,
        ax=ax,
        orientation='horizontal',
        fraction=0.1,
        pad=0.06,
        location='top',
        shrink=0.75,
        extend='both'
    )

    cbar.set_ticks(bins)
    
    cbar.ax.xaxis.set_major_formatter(
        ticker.FormatStrFormatter('%.1f')
        )
        
    cbar.set_label(label, fontsize=fontsize0, labelpad=15)
    cbar.ax.tick_params(labelsize=fontsize0, length=8, pad=8, width=2)
    cbar.outline.set_linewidth(2)
    
    if var =='Qmaxmin_mean_per':
        cbar.ax.xaxis.set_major_formatter(
            ticker.FormatStrFormatter('%.0f')
        )
        
        cbar.ax.tick_params(labelsize=fontsize0, length=8, pad=8, width=2)
    ax.set_axis_off()
    
    return cbar

def binned_plot_peak_ucuh_single(dfplot0,x_var,y_var,ax,fontsize0):
    dfplot0=dfplot0.copy()
    if x_var=='uh_ms' and y_var=='NHDhr_peakht':
        raw_color ='#f6dbd0'
        bin_color = '#b85441'
        symbol = 's'
    if x_var=='uh_ms' and y_var=='NHDhr_tpeak':
        raw_color ='#dce2d8'
        bin_color = '#297645'
        symbol = 's'
        
    if x_var=='uc_ms' and y_var=='NHDhr_peakht':
        raw_color = '#dee8f2'
        bin_color = '#4695be'
        symbol = 'o'
    
    if x_var=='uc_ms' and y_var=='NHDhr_tpeak':
        raw_color = '#f7ecd7'
        bin_color = '#d8b03c'
        symbol = 'o'
        
   
    rho_x, rho_y = 0.1, 0.1
              
    if x_var=='uh_ms' and y_var=='NHDhr_peakht':
        ax.set_ylabel('Peak height [h$^{-1}$]', fontsize=fontsize0)
    if x_var=='uh_ms' and y_var=='NHDhr_tpeak':
        ax.set_ylabel('Peak lag [h]', fontsize=fontsize0)
        ax.set_xlabel(r'$\mathrm{u}_{\mathrm{h}}$ [m/s]', fontsize=fontsize0)     
    if x_var=='uc_ms' and y_var=='NHDhr_tpeak':
        ax.set_xlabel(r'$\mathrm{u}_{\mathrm{c}}$ [m/s]', fontsize=fontsize0)
        
    spearman_corr, p_value = stats.spearmanr(dfplot0[x_var], dfplot0[y_var])
    rho_stars = significance_stars(p_value)
    ax.set_xscale('log')
    ax.set_yscale('log')
    
    x_center, y_stat, y_sem = binned_plot_sem_equal_num(dfplot0, x_var, y_var, n_bins=10, use_median=False, ax=None)
    
    ax.scatter(x=dfplot0[x_var], y=dfplot0[y_var], c=raw_color, s=50, marker=symbol,edgecolors=raw_color,alpha=0.5, zorder=1)
    
    ax.scatter(x_center, y_stat,
           marker=symbol,
           c=bin_color,
           s=180,
           edgecolors='black',
           linewidth=1.5,
           zorder=3)
    
    ax.errorbar(
        x_center,
        y_stat,
        yerr=y_sem,
        fmt='none',
        ecolor='black',
        elinewidth=2,
        capsize=5,
        capthick=2,
        zorder=2
    )
    

    rho_text = f"ρ={spearman_corr:.2f}"
    t_rho = ax.text(x=rho_x, y=rho_y, s=rho_text,
             fontsize=fontsize0, color='black',
             transform=ax.transAxes)
    ax.figure.canvas.draw()
    bbox = t_rho.get_window_extent(renderer=ax.figure.canvas.get_renderer())

    # Convert the text bounding box to axes coordinates
    inv = ax.transAxes.inverted()
    bbox_axes = inv.transform([[bbox.x1, bbox.y1]])
    star_x = bbox_axes[0][0] -0.01  # Slightly to the right
    star_y = rho_y + 0.02  # Slightly above
    
    # Add significance symbols beside the correlation
    ax.text(x=star_x, y=star_y, s=rho_stars,
            fontsize=fontsize0, fontweight='bold',
            color='black', transform=ax.transAxes)
    
    boxwidth=2
    ax.tick_params(direction='out',width=boxwidth,length=5,pad=8,labelsize=fontsize0-3)
    ax.tick_params(which='minor',width=boxwidth,length=3,direction='out')
    for spine in ['bottom','left','right','top']:
        ax.spines[spine].set_linewidth(boxwidth)


def GIUH_u(giuh_df,giuh_name,exa_giuh_peaks,peak_x,peak_y,ax,colors,fontsize0):
    if giuh_name==['GIUH_0.5uc','GIUH_0.75uc','GIUH_NHDhr','GIUH_1.25uc','GIUH_1.5uc']:
        labels = [r'$0.5\mathrm{u_c}$', r'$0.75\mathrm{u_c}$', r'$\mathrm{u_c}$', r'$1.25\mathrm{u_c}$', r'$1.5\mathrm{u_c}$']
       
    else:
        labels = [r'$0.5\mathrm{u_h}$', r'$0.75\mathrm{u_h}$', r'$\mathrm{u_h}$', r'$1.25\mathrm{u_h}$', r'$1.5\mathrm{u_h}$']
        ax.set_ylabel('GIUH [h$^{-1}$]', fontsize=fontsize0)

    for col, tpeak,peakht,label, color in zip(giuh_name,peak_x,peak_y, labels, colors):
        # peak curve
        ax.plot(
            giuh_df['lagtime'],
            giuh_df[col],
            color=color,
            lw=3,
            label=label
        )
        
        # Peak points
        ax.scatter(
            exa_giuh_peaks[tpeak],
            exa_giuh_peaks[peakht],
            color=color,
            s=250,
            edgecolor='black',
            linewidth=1.5,
            zorder=10
        )
        
        ax.set_xlabel('Lag time [h]', fontsize=fontsize0)
        
        boxwidth = 2

        ax.tick_params(direction='out',width=boxwidth,length=8,pad=8,labelsize=fontsize0)

        ax.tick_params(which='minor', width=boxwidth,length=8,direction='out')

        for spine in ['bottom','left','right','top']:
            ax.spines[spine].set_linewidth(boxwidth)
        
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
            
        ax.set_xlim(0, 60)
        
        if giuh_name==['GIUH_0.5uc','GIUH_0.75uc','GIUH_NHDhr','GIUH_1.25uc','GIUH_1.5uc']:
            ax.legend(fontsize=fontsize0-2, frameon=False, labelspacing=0.01,columnspacing=0.3,loc='upper right', 
                      bbox_to_anchor=(1.1, 1.18), ncol=2)
        else:
            ax.legend(fontsize=fontsize0-2, frameon=False, labelspacing=0.2, loc='upper right', 
                      bbox_to_anchor=(1.07, 1.22))

def fit_E_celerity(x, y, color, xlabel, ylabel, ax, fontsize,
                   relation, elasticity_label,
                   x_pos=0.5, y_offset=15):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    color = np.asarray(color)

    x1=np.log10(x)
    y1=np.log10(y)
    
    ax.scatter(
        x1,
        y1,
        color=color,
        edgecolor='black',
        marker='o',
        s=300,
        zorder=5
    )
    
    # linear fitting
    result = linregress(x1, y1)

    slope = result.slope
    intercept = result.intercept
    r2 = result.rvalue**2
    pvalue = result.pvalue

   # fitting line
    x_fit = np.linspace(x1.min(), x1.max(), 100)
    y_fit = slope * x_fit + intercept

    ax.plot(
       x_fit,
       y_fit,
       color='black',
       linewidth=3,
       linestyle='--'
   )
    
    
    # Label next to fitted line
    x_text = x1.min() + x_pos * (x1.max() - x1.min())
    y_text = slope * x_text + intercept

    equation = (
        rf'${relation}$' + '\n' +
        rf'${elasticity_label} = {slope:.2f}$'
        )

    ax.annotate(
        equation,
        xy=(x_text, y_text),
        xytext=(0, y_offset),
        textcoords='offset points',
        fontsize=fontsize,
        ha='left',
        va='bottom',
        color='black'
        )
   
    
    boxwidth=2
    ax.tick_params(direction='out',width=boxwidth,length=5,pad=8,labelsize=25)
    ax.tick_params(which='minor',width=boxwidth,length=3,direction='out')
    for spine in ['bottom','left','right','top']:
        ax.spines[spine].set_linewidth(boxwidth)
    
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

def boxplot_peak_u(df,cols, baseline, labels, colors, ax, fontsize0):  
    # Normalize by baseline
    base = df[baseline].replace(0, np.nan)
    data = [
       (df[col] / base).replace([np.inf, -np.inf], np.nan).dropna().values
       for col in cols
      ]

    bp = ax.boxplot(
        data,
        patch_artist=True,
        widths=0.4,
        showfliers=False,
        whis=1.5,
        medianprops=dict(color='black', linewidth=2),
        boxprops=dict(linewidth=2),
        whiskerprops=dict(linewidth=2),
        capprops=dict(linewidth=2)
    )
    ax.axhline(1, color='gray', linestyle='--', linewidth=2.5, zorder=0)

    for patch, color in zip(bp['boxes'], colors):
        patch.set_facecolor(color)
        patch.set_edgecolor('black')

   
    ax.set_xticks(np.arange(1, len(cols) + 1))
    ax.set_xticklabels(labels, fontsize=fontsize0,rotation=90)

    ax.tick_params(axis='both', direction='out',
                   width=2, length=8, labelsize=fontsize0)

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_linewidth(2)
    ax.spines['bottom'].set_linewidth(2)
    
    
def binned_plot_uc_uh(dfplot0,x_var,y_var,ax):
    dfplot0=dfplot0.copy()
    if y_var=='s_Huh':
        raw_color ='#f6dbd0'
        bin_color = '#b85441'
        symbol = 's'
    if y_var=='s_Tuh':
        raw_color ='#dce2d8'
        bin_color = '#297645'
        symbol = 's'
        
    if y_var=='s_Huc':
        raw_color = '#dee8f2'
        bin_color = '#4695be'
        symbol = 'o'
    
    if y_var=='s_Tuc':
        raw_color = '#f7ecd7'
        bin_color = '#d8b03c'
        symbol = 'o'
        
    if y_var=='s_Huh':
        lab0 = r'$\mathrm{E}_{\mathrm{H},\mathrm{uh}}$'
        rho_x, rho_y = 0.5, 0.65
    elif y_var=='s_Huc':
        lab0 = r'$\mathrm{E}_{\mathrm{H},\mathrm{uc}}$'
        rho_x, rho_y = 0.5, 0.35
           
    elif y_var=='s_Tuh':
        lab0 = r'$\mathrm{E}_{\mathrm{T},\mathrm{uh}}$'
        rho_x, rho_y = 0.5, 0.65
        
    elif y_var=='s_Tuc':
        lab0 = r'$\mathrm{E}_{\mathrm{T},\mathrm{uc}}$'
        rho_x, rho_y = 0.5, 0.25
        
       
    if y_var=='s_Huh':
        ax.set_ylabel('Peak height elasticity', fontsize=25)
        
    if y_var=='s_Tuh':
        ax.set_ylabel('Peak lag elasticity', fontsize=25)
    
    if x_var =='area_km2':
        ax.set_xlabel('Drainage area [km$^2$]', fontsize=25)
    
    df_clean = dfplot0[[x_var, y_var]].dropna()
    spearman_corr, p_value = stats.spearmanr(df_clean[x_var], df_clean[y_var])
    rho_stars = significance_stars(p_value)

    x_center, y_stat, y_sem = binned_plot_sem_equal_num(dfplot0, x_var, y_var, n_bins=15, use_median=False, ax=None)

    ax.scatter(x=dfplot0[x_var], y=dfplot0[y_var], c=raw_color, marker=symbol,s=50, edgecolors=raw_color,alpha=0.5, zorder=1)
    ax.scatter(x_center, y_stat,
           marker=symbol,
           c=bin_color,
           s=200,
           edgecolors='black',
           linewidth=1.5,
           label=lab0,
           zorder=3)
    
    ax.errorbar(
        x_center,
        y_stat,
        yerr=y_sem,
        fmt='none',
        ecolor='black',
        elinewidth=2,
        capsize=5,
        capthick=2,
        zorder=2
    )
    
    rho_text = f"ρ={spearman_corr:.2f}"
    t_rho = ax.text(x=rho_x, y=rho_y, s=rho_text,
             fontsize=25, color='black',
             transform=ax.transAxes)
    ax.figure.canvas.draw()
    bbox = t_rho.get_window_extent(renderer=ax.figure.canvas.get_renderer())

    # Convert the text bounding box to axes coordinates
    inv = ax.transAxes.inverted()
    bbox_axes = inv.transform([[bbox.x1, bbox.y1]])
    star_x = bbox_axes[0][0] +0.01  # Slightly to the right
    star_y = rho_y + 0.02  # Slightly above

    # Add significance symbols beside the correlation
    ax.text(x=star_x, y=star_y, s=rho_stars,
            fontsize=25, fontweight='bold',
            color='black', transform=ax.transAxes)
    
    boxwidth=1.5
    ax.tick_params(direction='out',width=boxwidth,length=5,pad=8,labelsize=25)
    ax.tick_params(which='minor',width=boxwidth,length=3,direction='out')
    for spine in ['bottom','left','right','top']:
        ax.spines[spine].set_linewidth(boxwidth)


def read_ras(hill_ras_path, flow_ras_path):

    with rasterio.open(hill_ras_path) as src:
        hill_len = src.read(1, masked=True).astype(float).filled(np.nan)
        extent_hill = rasterio.plot.plotting_extent(src)
        hill_transform = src.transform
        hill_crs = src.crs

    with rasterio.open(flow_ras_path) as src:
        flow_len = src.read(1, masked=True).astype(float).filled(np.nan)
        extent_flow = rasterio.plot.plotting_extent(src)
        flow_transform = src.transform
        flow_crs = src.crs

    # Check raster alignment
    if hill_len.shape != flow_len.shape or hill_transform != flow_transform or hill_crs != flow_crs:
        raise ValueError('Hillslope and channel rasters must share shape, transform, and CRS.')

    # Same valid pixels
    valid_mask = (
        np.isfinite(hill_len) &
        np.isfinite(flow_len) 
    )

    hill_len = np.where(valid_mask, hill_len, np.nan)
    flow_len = np.where(valid_mask, flow_len, np.nan)

    return hill_len, flow_len, extent_hill


def plot_ras(data, extent, ax, vmin, vmax,cmap):

    img = ax.imshow(
        data,
        cmap=cmap,
        extent=extent,
        vmin=vmin,
        vmax=vmax
    )

    ax.axis('off')
    return img

def make_figure_1a(basin, example_id, data_dir):
    """Plot the stream network of the example catchment."""
    # Input files
    dem_path = data_dir / f'DEM_{example_id}.tif'
    network_path = data_dir / f'USGS_{example_id}_nhdhr_network.gpkg'

    # Read  DEM
    with rasterio.open(dem_path) as src:

        dem_crs = src.crs
        dx, dy = src.res
        transform = src.transform

        dem = src.read(1, masked=True).astype(float).filled(np.nan)
        extent = plotting_extent(dem, transform)

    # Reproject basin boundary and stream network
    basin = basin.to_crs(dem_crs)
    streams = gpd.read_file(network_path).to_crs(dem_crs)

    # # Temporarily fill NoData pixels for hillshade calculation
    # invalid = ~np.isfinite(dem)

    # indices = distance_transform_edt(
    #     invalid,
    #     return_distances=False,
    #     return_indices=True
    # )

    # dem_filled = dem[tuple(indices)]

    # Generate grayscale shaded relief
    ls = LightSource(
        azdeg=315,
        altdeg=30
    )

    rgb = ls.shade(
        dem,
        cmap=plt.cm.Greys_r,
        vert_exag=5,
        dx=dx,
        dy=dy,
        blend_mode='soft',
        vmin=np.nanmin(dem),
        vmax=np.nanmax(dem)
    )

    # Lighten the DEM background
    rgb[:, :, :3] = np.clip(
        rgb[:, :, :3] * 0.65 + 0.45,
        0, 1
    )

    # # Make NoData pixels transparent
    # rgb[invalid, 3] = 0

    # Create figure
    fig, ax = plt.subplots(figsize=(8, 8))

    # Plot shaded relief
    ax.imshow(
        rgb,
        extent=extent,
        origin='upper',
        interpolation='bilinear',
        zorder=1
    )

    # Plot stream network by Strahler order
    orders = sorted(
        streams['StreamOrde'].dropna().unique()
    )

    for order in orders:

        sub = streams[streams['StreamOrde'] == order]

        sub.plot(
            ax=ax,
            color='#2166AC',
            linewidth=0.85 * float(order)**1.3,
            zorder=2
        )

    # Plot basin boundary
    basin.boundary.plot(
        ax=ax,
        color='#333333',
        linewidth=1.0,
        zorder=3
    )

    # Set map extent
    xmin, ymin, xmax, ymax = basin.total_bounds

    buffer = max(xmax - xmin, ymax - ymin) * 0.03

    ax.set_xlim(xmin - buffer, xmax + buffer)
    ax.set_ylim(ymin - buffer, ymax + buffer)

    # Figure layout
    
    ax.set_axis_off()

    fig.patch.set_facecolor('white')
    ax.set_facecolor('white')

    fig.tight_layout(pad=0)
    
    return fig

def make_figure_1bd(example_id, giuh_time,data_dir):
    """Plot flowpath length distributions and runoff responses
    for the example catchment (Figures 1b–d).
    """

    flowpath_path = data_dir / f'all_distance_{example_id}_NHDHR.csv'

    example_flowpaths = pd.read_csv(flowpath_path)
  
    hill_length = example_flowpaths[
        example_flowpaths['Hill_dis'] != 0
    ]

    # Read RRD and peak statistics
    rrd_path = sorted(data_dir.glob(f'*{example_id}*RRD*txt'))[0]
    rrdpeak_path = sorted(data_dir.glob(f'*{example_id}*peakstats*txt'))[0]

    tmp_rrd = pd.read_csv(rrd_path, sep='\t')
    tmp_rrdpeak = pd.read_csv(rrdpeak_path, sep='\t')

    # Normalize RRD by runoff coefficient
    tmp_rrd['rRRD'] = (
        tmp_rrd['RRD_p1|all'] / tmp_rrdpeak['rc'].iloc[0]
    )

    
    fontsize0 = 17

    fig, axes = plt.subplots(
        1, 3,
        figsize=(10, 3.5)
    )

    # =====================================================
    # (b) Hillslope flowpath length
    # =====================================================
    ax = axes[0]

    ax.hist(
        hill_length['Hill_dis'].dropna() / 1000,
        bins=25,
        color='#B5A18C',
        edgecolor='white',
        linewidth=0.5,
        density=True
    )

    ax.set_xlabel(
        'Hillslope flowpath\nlength [km]',
        fontsize=fontsize0
    )

    ax.set_ylabel(
        'Probability density',
        fontsize=fontsize0
    )

    # =====================================================
    # (c) Channel flowpath length
    # =====================================================
    ax = axes[1]

    ax.hist(
        example_flowpaths['channel_dis'].dropna() / 1000,
        bins=25,
        color='#80A5A0',
        edgecolor='white',
        linewidth=0.5,
        density=True
    )

    ax.set_xlabel(
        'Channel flowpath\nlength [km]',
        fontsize=fontsize0
    )

    ax.set_ylabel(
        'Probability density',
        fontsize=fontsize0
    )

    # =====================================================
    # (d) GIUH and RRD
    # =====================================================
    ax = axes[2]

    ax.plot(
        giuh_time['lagtime'],
        giuh_time['GIUH_NHDhr'],
        color='#527C9B',
        linestyle='-',
        marker='s',
        markersize=5,
        linewidth=2,
        label='GIUH'
    )

    ax.plot(
        tmp_rrd['lagtime'],
        tmp_rrd['rRRD'],
        color='#999999',
        linestyle='-',
        marker='o',
        markerfacecolor='white',
        markeredgewidth=1.2,
        markersize=5,
        linewidth=2,
        label='rRRD'
    )

    ax.set_xlabel(
        'Lag time [h]',
        fontsize=fontsize0
    )

    ax.set_ylabel(
        'Runoff\nresponse [h$^{-1}$]',
        fontsize=fontsize0
    )

    ax.legend(
        frameon=False,
        fontsize=fontsize0
    )

    ax.set_xlim(-8, 250)
    ax.set_ylim(bottom=-0.001)

    # =====================================================
    # 3. Figure layout
    # =====================================================
    for ax in axes:

        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        ax.tick_params(
            direction='out',
            width=1.5,
            length=8,
            labelsize=fontsize0
        )

        ax.spines['left'].set_linewidth(1.5)
        ax.spines['bottom'].set_linewidth(1.5)

    fig.tight_layout(w_pad=0.5)

    # Move the second subplot slightly to the left
    pos = axes[1].get_position()

    axes[1].set_position([
        pos.x0 - 0.025,
        pos.y0,
        pos.width,
        pos.height
    ])

    return fig

def make_figure_2(station, giuh_df, example_id):
    """Plot GIUH responses and peak elasticities for an example catchment."""

    # Select the example catchment
    station_id = station['hru_id'].astype(str).str.zfill(8)

    exa_giuh_peaks = station.loc[
        station_id == example_id
    ].iloc[0]

    # Celerity perturbation factors
    factors = np.array([0.5, 0.75, 1.0, 1.25, 1.5])

    # Hillslope and channel celerities [m/h]
    uhs = exa_giuh_peaks['uh_mh'] * factors
    ucs = exa_giuh_peaks['uc_mh'] * factors

    # GIUH column names
    giuhs_uh_name = [
        'GIUH_0.5uh', 'GIUH_0.75uh', 'GIUH_NHDhr',
        'GIUH_1.25uh', 'GIUH_1.5uh'
    ]

    giuhs_uc_name = [
        'GIUH_0.5uc', 'GIUH_0.75uc', 'GIUH_NHDhr',
        'GIUH_1.25uc', 'GIUH_1.5uc'
    ]

    # Peak height column names
    peakht_uh_name = [
        'peakht_0.5uh', 'peakht_0.75uh', 'NHDhr_peakht',
        'peakht_1.25uh', 'peakht_1.5uh'
    ]

    peakht_uc_name = [
        'peakht_0.5uc', 'peakht_0.75uc', 'NHDhr_peakht',
        'peakht_1.25uc', 'peakht_1.5uc'
    ]

    # Peak lag column names
    tpeak_uh_name = [
        'tpeak_0.5uh', 'tpeak_0.75uh', 'NHDhr_tpeak',
        'tpeak_1.25uh', 'tpeak_1.5uh'
    ]

    tpeak_uc_name = [
        'tpeak_0.5uc', 'tpeak_0.75uc', 'NHDhr_tpeak',
        'tpeak_1.25uc', 'tpeak_1.5uc'
    ]

    # Extract peak heights and peak lags
    peakht_uh = exa_giuh_peaks[peakht_uh_name].to_numpy(dtype=float)
    peakht_uc = exa_giuh_peaks[peakht_uc_name].to_numpy(dtype=float)

    tpeak_uh = exa_giuh_peaks[tpeak_uh_name].to_numpy(dtype=float)
    tpeak_uc = exa_giuh_peaks[tpeak_uc_name].to_numpy(dtype=float)

    # Define colors
    colors_uh = plt.cm.Oranges(np.linspace(0.2, 0.99, 5))
    colors_uc = plt.cm.Blues(np.linspace(0.2, 0.99, 5))

    # Create figure
    fontsize = 26

    fig, axes = plt.subplots(
        2, 3,
        figsize=(22, 10),
        gridspec_kw={'width_ratios': [1.2, 1, 1]},
        sharey='col'
    )

    # -------------------------------------------------
    # (a) GIUH under different hillslope celerities
    # -------------------------------------------------
    GIUH_u(
        giuh_df, giuhs_uh_name, exa_giuh_peaks,
        tpeak_uh_name, peakht_uh_name,
        axes[0, 0], colors_uh, fontsize
    )

    # -------------------------------------------------
    # (b) Peak height vs hillslope celerity
    # -------------------------------------------------
    fit_E_celerity(
        uhs, peakht_uh, colors_uh,
        r'$\log_{10}(\mathrm{u_h})$ [m/h]',
        r'$\log_{10}(\mathrm{H})$ [$\mathrm{h}^{-1}$]',
        axes[0, 1], fontsize,
        relation=r'\mathrm{H}\sim \mathrm{u}_{\mathrm{h}}^{\mathrm{E}_{\mathrm{H},\mathrm{uh}}}',
        elasticity_label=r'\mathrm{E}_{\mathrm{H},\mathrm{uh}}',
        x_pos=0.35,
        y_offset=-65
    )

    # -------------------------------------------------
    # (c) Peak lag vs hillslope celerity
    # -------------------------------------------------
    fit_E_celerity(
        uhs, tpeak_uh, colors_uh,
        r'$\log_{10}(\mathrm{u_h})$ [m/h]',
        r'$\log_{10}(\mathrm{T})$ [h]',
        axes[0, 2], fontsize,
        relation=r'\mathrm{T}\sim \mathrm{u}_{\mathrm{h}}^{\mathrm{E}_{\mathrm{T},\mathrm{uh}}}',
        elasticity_label=r'\mathrm{E}_{\mathrm{T},\mathrm{uh}}',
        x_pos=0.30,
        y_offset=20
    )

    # -------------------------------------------------
    # (d) GIUH under different channel celerities
    # -------------------------------------------------
    GIUH_u(
        giuh_df, giuhs_uc_name, exa_giuh_peaks,
        tpeak_uc_name, peakht_uc_name,
        axes[1, 0], colors_uc, fontsize
    )

    # -------------------------------------------------
    # (e) Peak height vs channel celerity
    # -------------------------------------------------
    fit_E_celerity(
        ucs, peakht_uc, colors_uc,
        r'$\log_{10}(\mathrm{u_c})$ [m/h]',
        r'$\log_{10}(\mathrm{H})$ [$\mathrm{h}^{-1}$]',
        axes[1, 1], fontsize,
        relation=r'\mathrm{H}\sim \mathrm{u}_{\mathrm{c}}^{\mathrm{E}_{\mathrm{H},\mathrm{uc}}}',
        elasticity_label=r'\mathrm{E}_{\mathrm{H},\mathrm{uc}}',
        x_pos=0.25,
        y_offset=35
    )

    # -------------------------------------------------
    # (f) Peak lag vs channel celerity
    # -------------------------------------------------
    fit_E_celerity(
        ucs, tpeak_uc, colors_uc,
        r'$\log_{10}(\mathrm{u_c})$ [m/h]',
        r'$\log_{10}(\mathrm{T})$ [h]',
        axes[1, 2], fontsize,
        relation=r'\mathrm{T}\sim \mathrm{u}_{\mathrm{c}}^{\mathrm{E}_{\mathrm{T},\mathrm{uc}}}',
        elasticity_label=r'\mathrm{E}_{\mathrm{T},\mathrm{uc}}',
        x_pos=0.35,
        y_offset=15
    )

    # Share x-axis for GIUH panels
    axes[1, 0].sharex(axes[0, 0])

    # Axis labels
    for i in range(2):

        axes[i, 0].set_ylabel(
            r'Runoff response [h$^{-1}$]',
            fontsize=fontsize
        )

        axes[i, 1].set_ylabel(
            r'$\log_{10}(\mathrm{H})$ [$\mathrm{h}^{-1}$]',
            fontsize=fontsize
        )

        axes[i, 2].set_ylabel(
            r'$\log_{10}(\mathrm{T})$ [h]',
            fontsize=fontsize
        )

        axes[i, 0].set_xlabel(
            'Lag time [h]',
            fontsize=fontsize
        )

    for j in [1, 2]:

        axes[0, j].set_xlabel(
            r'$\log_{10}(\mathrm{u}_{\mathrm{h}})$ [m/h]',
            fontsize=fontsize
        )

        axes[1, j].set_xlabel(
            r'$\log_{10}(\mathrm{u}_{\mathrm{c}})$ [m/h]',
            fontsize=fontsize
        )

    # Panel labels
    for ax, label in zip(axes.flat, 'abcdef'):

        ax.text(
            0.02, 1.12, label,
            transform=ax.transAxes,
            fontsize=fontsize + 4,
            fontweight='bold',
            va='top',
            ha='left'
        )

    # Adjust figure layout
    fig.subplots_adjust(
        wspace=0.5,
        hspace=0.54
    )

    return fig

def make_figure_3(station, usa):
    station = station.copy()
    xvars= ['uh_ms','uc_ms']
    varlist=['NHDhr_peakht','NHDhr_tpeak']
    fontsize0=28
    fig = plt.figure(figsize=(25, 12))
    gs = fig.add_gridspec(
        1, 3,
        width_ratios=[2.5, 0.15, 1.2],
        wspace=0.0
    )

    # Left: 2x2 maps
    gs_map = gs[0, 0].subgridspec(
        2, 2,
        wspace=0.0,
        hspace=0.3
    )

    # Right: 2x2 scatter plots
    gs_scatter = gs[0, 2].subgridspec(
        2, 2,
        wspace=0.12,
        hspace=0.08
    )

    # Map axes
    ax_map1 = fig.add_subplot(gs_map[0, 0])
    ax_map3 = fig.add_subplot(gs_map[0, 1])
    ax_map2 = fig.add_subplot(gs_map[1, 0])
    ax_map4 = fig.add_subplot(gs_map[1, 1])

    # Scatter axes with shared axes
    ax_s1 = fig.add_subplot(gs_scatter[0, 0])
    ax_s2 = fig.add_subplot(gs_scatter[0, 1], sharey=ax_s1)
    ax_s3 = fig.add_subplot(gs_scatter[1, 0], sharex=ax_s1)
    ax_s4 = fig.add_subplot(gs_scatter[1, 1], sharex=ax_s2, sharey=ax_s3)

    var='NHDhr_peakht_log'
    station[var]=np.log10(station['NHDhr_peakht'])
    vmin = station[var].quantile(0.1)
    vmax = station[var].quantile(0.85)
    bins_H = np.linspace(vmin, vmax, 5)
    cbar1 =map_single(station, 'NHDhr_peakht_log', 'viridis_r',
               usa, bins_H, 'log$_{10}$H [h$^{-1}$]', ax_map1, fontsize0)

    var='NHDhr_tpeak_log'
    station[var]=np.log10(station['NHDhr_tpeak'])
    vmin = station[var].quantile(0.1)
    vmax = station[var].quantile(0.85)
    bins_T = np.linspace(vmin, vmax, 5)
    cbar2 =map_single(station, 'NHDhr_tpeak_log', 'inferno',
               usa,bins_T, 'log$_{10}$T [h]', ax_map2, fontsize0)

    var='log_uh_ms'
    station[var]=np.log10(station['uh_ms'])
    vmin = station[var].quantile(0.1)
    vmax = station[var].quantile(0.85)
    bins_uh = np.linspace(vmin, vmax, 5)
    cbar3 =map_single(station, 'log_uh_ms', 'viridis_r',
               usa,bins_uh, r'$\log_{10}(\mathrm{u}_\mathrm{h})$ [m/s]', ax_map3, fontsize0)

    var='log_uc_ms'
    station[var]=np.log10(station['uc_ms'])
    vmin = station[var].quantile(0.1)
    vmax = station[var].quantile(0.85)
    bins_uc = np.linspace(vmin, vmax, 5)
    cbar4 =map_single(station, 'log_uc_ms', 'inferno_r',
               usa, bins_uc, r'$\log_{10}(\mathrm{u}_\mathrm{c})$ [m/s]', ax_map4, fontsize0)

    binned_plot_peak_ucuh_single(station,'uh_ms','NHDhr_peakht',ax_s1, fontsize0)
    binned_plot_peak_ucuh_single(station,'uc_ms','NHDhr_peakht',ax_s2, fontsize0)
    binned_plot_peak_ucuh_single(station,'uh_ms','NHDhr_tpeak',ax_s3, fontsize0)
    binned_plot_peak_ucuh_single(station,'uc_ms','NHDhr_tpeak',ax_s4, fontsize0)

    # Hide repeated labels
    for ax in [ax_s2, ax_s4]:
        ax.tick_params(axis='y', labelleft=False)
        ax.set_ylabel('')

    for ax in [ax_s1, ax_s2]:
        ax.tick_params(axis='x', labelbottom=False)
        ax.set_xlabel('')
    
    # Move all four maps downward
    dy = -0.04  # Shift maps and colorbars downward

    for ax, cbar in zip(
        [ax_map1, ax_map2, ax_map3, ax_map4],
        [cbar1, cbar2, cbar3, cbar4]
    ):
        # Move map
        pos = ax.get_position()
        ax.set_position([
            pos.x0,
            pos.y0 + dy,
            pos.width,
            pos.height
        ])

        # Move colorbar
        pos_cb = cbar.ax.get_position()
        cbar.ax.set_position([
            pos_cb.x0,
            pos_cb.y0 + dy,
            pos_cb.width,
            pos_cb.height
        ])
    
    height_scale = 0.85  # Reduce the overall scatter-plot height

    scatter_axes = [ax_s1, ax_s2, ax_s3, ax_s4]

    # Vertical center of the scatter-plot group
    ymin = min(ax.get_position().y0 for ax in scatter_axes)
    ymax = max(ax.get_position().y1 for ax in scatter_axes)
    ycenter = (ymin + ymax) / 2

    for ax in scatter_axes:
        pos = ax.get_position()

        new_height = pos.height * height_scale
        new_y = ycenter + (pos.y0 - ycenter) * height_scale

        ax.set_position([
            pos.x0,
            new_y,
            pos.width,
            new_height
        ])
    
    fig.canvas.draw()

    dx = 0.02  # Move the map columns closer together

    for ax, cbar, shift in zip(
        [ax_map1, ax_map2, ax_map3, ax_map4],
        [cbar1, cbar2, cbar3, cbar4],
        [dx, dx, -dx, -dx]
    ):
        # Move map
        pos = ax.get_position()
        ax.set_position([
            pos.x0 + shift,
            pos.y0,
            pos.width,
            pos.height
        ])

        # Move colorbar
        pos_cb = cbar.ax.get_position()
        cbar.ax.set_position([
            pos_cb.x0 + shift,
            pos_cb.y0,
            pos_cb.width,
            pos_cb.height
        ])
    
    panel_axes = [
        ax_map1, ax_map2,
        ax_map3, ax_map4,
        ax_s1, ax_s3,
        ax_s2, ax_s4
    ]

    for label, ax in zip('abcdefgh', panel_axes):
        if label in 'abcd':
          x, y = 0.06, 1.1
        else:
          x, y = 0.02, 0.98
        ax.text(
            x, y, f'{label}',
            transform=ax.transAxes,
            fontsize=30,
            fontweight='bold',
            ha='left',
            va='top'
        )

    return fig


def make_figure_4(station, giuh_df, example_id):
    peakht_uc_name = ['peakht_0.5uc','peakht_0.75uc','peakht_1.25uc','peakht_1.5uc']
    peakht_uh_name = ['peakht_0.5uh','peakht_0.75uh','peakht_1.25uh','peakht_1.5uh']
    tpeak_uc_name = ['tpeak_0.5uc','tpeak_0.75uc','tpeak_1.25uc','tpeak_1.5uc']
    tpeak_uh_name = ['tpeak_0.5uh','tpeak_0.75uh','tpeak_1.25uh','tpeak_1.5uh']

    giuhs_uc_name=['GIUH_0.5uc','GIUH_0.75uc','GIUH_NHDhr','GIUH_1.25uc','GIUH_1.5uc']
    giuhs_uh_name=['GIUH_0.5uh','GIUH_0.75uh','GIUH_NHDhr','GIUH_1.25uh','GIUH_1.5uh']

    # plot GIUH curves
    # giuh~uc
    colors_uc = plt.cm.Blues(np.linspace(0.2, 0.99, 5))
    colors_uh = plt.cm.Oranges(np.linspace(0.2, 0.99, 5))
    
    colors_uc_box = colors_uc[[0, 1, 3, 4]]
    colors_uh_box = colors_uh[[0, 1, 3, 4]]

    labels_uc = ['0.5', '0.75',  '1.25', '1.5']
    labels_uc = [r'$0.5\mathrm{u_c}$', r'$0.75\mathrm{u_c}$',  r'$1.25\mathrm{u_c}$', r'$1.5\mathrm{u_c}$']

    labels_uh = [r'$0.5\mathrm{u_h}$', r'$0.75\mathrm{u_h}$',  r'$1.25\mathrm{u_h}$', r'$1.5\mathrm{u_h}$']

    fig = plt.figure(figsize=(16, 5))
    gs = fig.add_gridspec(
        1, 5,
        width_ratios=[1, 1, 0.4, 1, 1],
        wspace=0.15
    )

    
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)
    ax1_empty = fig.add_subplot(gs[0, 2])
    ax3 = fig.add_subplot(gs[0, 3])
    ax4 = fig.add_subplot(gs[0, 4], sharey=ax3)

    ax1_empty.axis('off')
    
    fontsize0 = 28

    boxplot_peak_u(station, peakht_uh_name, 'NHDhr_peakht',
                   labels_uh, colors_uh_box, ax1, fontsize0)

    boxplot_peak_u(station, peakht_uc_name, 'NHDhr_peakht',
                   labels_uc, colors_uc_box, ax2, fontsize0)

    boxplot_peak_u(station, tpeak_uh_name, 'NHDhr_tpeak',
                   labels_uh, colors_uh_box, ax3, fontsize0)

    boxplot_peak_u(station, tpeak_uc_name, 'NHDhr_tpeak',
                   labels_uc, colors_uc_box, ax4, fontsize0)

    ax1.set_ylabel('Normalized peak height', fontsize=fontsize0, labelpad=5)
    ax1.yaxis.set_label_coords(-0.4, 0.35)
    ax3.set_ylabel('Normalized peak lag', fontsize=fontsize0)
    ax3.yaxis.set_label_coords(-0.35, 0.45)


    # Hide duplicate y-axis labels
    ax2.tick_params(labelleft=False)
    ax4.tick_params(labelleft=False)
    
    # Panel labels (a)-(f)
    for i, ax in enumerate([ax1, ax2, ax3, ax4]):
        ax.text(
            0.02, 1.02, f'{chr(97+i)}',
            transform=ax.transAxes,
            fontsize=fontsize0+2,
            fontweight='bold'
        )
    return fig


def make_figure_5(station):
    """Plot the celerity elasticities against drainage area."""
    xvar = 'area_km2'

    fig, axes = plt.subplots(1,2, figsize=(18, 7))
    binned_plot_uc_uh(station,xvar,'s_Huh',axes[0])
    binned_plot_uc_uh(station,xvar,'s_Huc',axes[0])

    binned_plot_uc_uh(station,xvar,'s_Tuh',axes[1])
    binned_plot_uc_uh(station,xvar,'s_Tuc',axes[1])

    axes[0].legend(
        fontsize=25,
        frameon=True,
        loc='best'
    )

    axes[1].legend(
        fontsize=25,
        frameon=True,
        loc='best'
    )

    fig.subplots_adjust(wspace=0.3)

    # Panel labels (a)-(f)
    for i, ax in enumerate([axes[0], axes[1]]):
        ax.text(
            0.02, 1.02, f'{chr(97+i)}',
            transform=ax.transAxes,
            fontsize=27,
            fontweight='bold'
        )
    return fig


def make_figure_6(station, example_id, data_dir):

    hill_ras_path = data_dir / f'hillslope_len_nhdhr_{example_id}.tif'

    flow_ras_path = data_dir / f'flow_len_nhdhr_{example_id}.tif'

    hill_len, flow_len, extent = read_ras(hill_ras_path,flow_ras_path)

    netshp  = gpd.read_file(data_dir / f'USGS_{example_id}_nhdhr_network.gpkg')
    # --------------------------------------------------
    # Get celerities
    station_id = station['hru_id'].astype(str).str.zfill(8)
    uc_exm = station.loc[station_id == example_id, 'uc_mh'].iloc[0]
    uh_exm = station.loc[station_id == example_id, 'uh_mh'].iloc[0]

   
    # Column 1: 0.5 uh
    th_05 = hill_len / (0.5 * uh_exm)
    tc_base = flow_len / uc_exm

    total_1 = th_05 + tc_base

    # Column 2: 1.5 uh
    th_15 = hill_len / (1.5 * uh_exm)

    total_2 = th_15 + tc_base

    # Column 3: 0.5 uc
    th_base = hill_len / uh_exm
    tc_05 = flow_len / (0.5 * uc_exm)

    total_3 = th_base + tc_05

    # Column 4: 1.5 uc
    tc_15 = flow_len / (1.5 * uc_exm)

    total_4 = th_base + tc_15

    # --------------------------------------------------
    # Shared color limits

    # (a)-(b): th
    th_all = np.concatenate([
        th_05[np.isfinite(th_05)],
        th_15[np.isfinite(th_15)]
    ])
    th_vmin, th_vmax = np.percentile(th_all, [5, 95])


    # (c)-(d): tc
    tc_all = np.concatenate([
        tc_05[np.isfinite(tc_05)],
        tc_15[np.isfinite(tc_15)]
    ])
    tc_vmin, tc_vmax = np.percentile(tc_all, [5, 95])


    # (e)-(f): total time, varying uh
    total_ef = np.concatenate([
        total_1[np.isfinite(total_1)],
        total_2[np.isfinite(total_2)]
    ])
    total_ef_vmin, total_ef_vmax = np.percentile(total_ef, [5, 95])


    # (g)-(h): total  time, varying uc
    total_gh = np.concatenate([
        total_3[np.isfinite(total_3)],
        total_4[np.isfinite(total_4)]
    ])
    total_gh_vmin, total_gh_vmax = np.percentile(total_gh, [5, 95])

    fontsize0=30
    fig = plt.figure(figsize=(24, 13))

    gs = fig.add_gridspec(
        4, 4,
        height_ratios=[1, 0.12, 1, 0.12],
        left=0.04,
        right=0.97,
        top=0.92,
        bottom=0.06,
        wspace=0.01,
        hspace=0.23
    )

    axes = np.empty((2, 4), dtype=object)

    for j in range(4):
        axes[0, j] = fig.add_subplot(gs[0, j])
        axes[1, j] = fig.add_subplot(gs[2, j])

    row1_data = [th_05, th_15, tc_05, tc_15]
    row2_data = [total_1, total_2, total_3, total_4]

    titles = [
        'Lower hillslope celerity\n' + r'$0.5\mathrm{u_h},\,\mathrm{u_c}$',
        'Higher hillslope celerity\n' + r'$1.5\mathrm{u_h},\,\mathrm{u_c}$',
        'Lower channel celerity\n' + r'$\mathrm{u_h},\,0.5\mathrm{u_c}$',
        'Higher channel celerity\n' + r'$\mathrm{u_h},\,1.5\mathrm{u_c}$'
    ]

    cmap_th = 'viridis_r'
    cmap_tc = 'Greys'
    cmap_total = 'cividis_r'

    imgs_row1 = []
    imgs_row2 = []

    for j in range(4):

        # First row
        if j < 2:
            vmin, vmax = th_vmin, th_vmax
            cmap = cmap_th
        else:
            vmin, vmax = tc_vmin, tc_vmax
            cmap = cmap_tc

        img1 = plot_ras(
            row1_data[j],
            extent,
            axes[0, j],
            vmin,
            vmax,
            cmap
        )

        # Second row
        if j < 2:
            total_vmin = total_ef_vmin
            total_vmax = total_ef_vmax
        else:
            total_vmin= total_gh_vmin
            total_vmax = total_gh_vmax
        img2 = plot_ras(
            row2_data[j],
            extent,
            axes[1, j],
            total_vmin,
            total_vmax,
            cmap_total
        )

        imgs_row1.append(img1)
        imgs_row2.append(img2)

        axes[0, j].set_title(
            titles[j],
            fontsize=fontsize0,
            pad=15
        )
    
        #netshp.plot(color='white',linewidth=2,ax=axes[0, j])

    # --------------------------------------------------
    # Three horizontal shared colorbars

    def add_shared_cbar(fig, img, gs_position, label,
                        width_ratio=0.55, y_offset=0.03):

        # Get GridSpec position
        temp_ax = fig.add_subplot(gs_position)
        pos = temp_ax.get_position()
        temp_ax.remove()

        # Shorten and center colorbar
        width = pos.width * width_ratio
        height = 0.018

        x = pos.x0 + (pos.width - width) / 2
        y = pos.y0 + (pos.height - height) / 2 + y_offset

        cax = fig.add_axes([x, y, width, height])

        cbar = fig.colorbar(
            img,
            cax=cax,
            orientation='horizontal',
            extend='both'
        )

        cbar.set_label(
            label,
            fontsize=fontsize0,
            labelpad=6
        )

        cbar.ax.tick_params(
            labelsize=fontsize0,
            width=2,
            length=5
        )

        cbar.outline.set_linewidth(2)

        cbar.ax.xaxis.set_major_formatter(
            FormatStrFormatter('%.0f')
        )

        return cbar

    # --------------------------------------------------
    # First row
   
    # (a)-(b): hillslope travel time
    cbar_th = add_shared_cbar(
        fig,
        imgs_row1[0],
        gs[1, 0:2],
        r'Hillslope response time $\mathrm{t_h}$ [h]',
        width_ratio=0.55,
        y_offset=0.05
    )

    # (c)-(d): channel travel time
    cbar_tc = add_shared_cbar(
        fig,
        imgs_row1[2],
        gs[1, 2:4],
        r'Channel response time $\mathrm{t_c}$ [h]',
        width_ratio=0.55,
        y_offset=0.05
    )


    # --------------------------------------------------
    # Second row
    # (e)-(f): total travel time
    cbar_total_ef = add_shared_cbar(
        fig,
        imgs_row2[0],
        gs[3, 0:2],
        r'Total response time $\mathrm{t_h+t_c}$ [h]',
        width_ratio=0.55,
        y_offset=0.05
    )

    # (g)-(h): total travel time
    cbar_total_gh = add_shared_cbar(
        fig,
        imgs_row2[2],
        gs[3, 2:4],
        r'Total response time $\mathrm{t_h+t_c}$ [h]',
        width_ratio=0.55,
        y_offset=0.05
    )


    # --------------------------------------------------
    #  Panel labels: a-d only
   
    for i, ax in enumerate(axes.flat):

        ax.text(
            -0.05,
            0.8,
            f'{chr(97+i)}',
            transform=ax.transAxes,
            fontsize=fontsize0+2,
            fontweight='bold',
            va='bottom',
            ha='left'
        )
    
    # --------------------------------------------------
    # Add zoom-in insets to all 8 maps
   
    # Use the same zoom region for all maps
    xmin, xmax, ymin, ymax = extent

    dx = xmax - xmin
    dy = ymax - ymin

    # Select a region near the center of the catchment
    zoom_xlim = (xmin + 0.48 * dx, xmin + 0.55 * dx)
    zoom_ylim = (ymin + 0.48 * dy, ymin + 0.55 * dy)

    # Data corresponding to each main panel
    all_data = [
        [th_05, th_15, tc_05, tc_15],
        [total_1, total_2, total_3, total_4]
    ]

    for i in range(2):
        for j in range(4):

            ax = axes[i, j]
            data = all_data[i][j]
        
            # Skip (c) and (d)
            if i == 0 and j >= 2:
               continue

            # Match the main panel colormap and color limits
            if i == 0:
                if j < 2:
                    cmap = cmap_th
                    vmin, vmax = th_vmin, th_vmax
                else:
                    cmap = cmap_tc
                    vmin, vmax = tc_vmin, tc_vmax
            else:
                cmap = cmap_total
                vmin, vmax = ((total_ef_vmin, total_ef_vmax) if j < 2
                              else (total_gh_vmin, total_gh_vmax))

            # Create the inset
            if i == 1 and j == 3:
                x_offset = -0.4
                loc0='upper left'
                loc1, loc2 = 1, 4
            else:
                x_offset = 0.6
                loc0='upper right'
                loc1, loc2 = 2, 3

            
            axins = inset_axes(
                ax,
                width="60%",
                height="60%",
                loc=loc0,
                bbox_to_anchor=(x_offset, -0.25, 1, 1),
                bbox_transform=ax.transAxes,
                borderpad=0.8
            )

            axins.imshow(
                data,
                extent=extent,
                origin='upper',
                cmap=cmap,
                vmin=vmin,
                vmax=vmax,
                interpolation='nearest'
            )

            axins.set_xlim(*zoom_xlim)
            axins.set_ylim(*zoom_ylim)

            axins.set_xticks([])
            axins.set_yticks([])
        
            # Plot river network only in the inset
            netshp.plot(
                ax=axins,
                color='#116bba',
                linewidth=3,
                zorder=10
            )


            # Style the inset border
            for spine in axins.spines.values():
                spine.set_linewidth(2)
                spine.set_edgecolor('black')

            # Connect the inset to the selected area
            rect_patch, connector1, connector2 = mark_inset(
                ax,
                axins,
                loc1=loc1,
                loc2=loc2,
                fc='none',
                ec='black',
                lw=1.8
            )
        
            # White halo around black lines
            for artist in [rect_patch, connector1, connector2]:
                artist.set_path_effects([
                    pe.Stroke(linewidth=6, foreground='white'),
                    pe.Normal()
                    ])
                artist.set_zorder(20)
    return fig


def save_figure(fig, output_dir, figure_number):   
    output = output_dir / f'Figure_{figure_number}.png'
    fig.savefig(output, dpi=300, bbox_inches='tight')
    print(f'Saved: {output}')
    plt.close(fig)

def main():
    """Load input data and reproduce Figures 1-6."""

    # Define input and output directories
    data_dir = Path(__file__).resolve().parent

    output_dir = data_dir / "figures"
    output_dir.mkdir(parents=True, exist_ok=True)

    # Example catchment
    example_id = "05408000"

    print(f"Input directory: {data_dir}")
    print(f"Output directory: {output_dir}")

    # Load station data
    station = gpd.read_file(
        data_dir / "camels_GIUH.gpkg"
    )

    # Load US state boundaries
    usa = gpd.read_file(
        data_dir / "cb_2018_us_state_20m.gpkg"
    ).to_crs(station.crs)

    # Load example GIUH data
    giuh_df = pd.read_csv(
        data_dir / f"GIUH_lagtime_{example_id}.txt",
        sep="\t"
    )
    
    # Load example basin boundary
    exm_basin = gpd.read_file(
        data_dir / "USGS_05408000_basin.gpkg")
    
    
    # Figure 1a: stream network of an example basin
    fig = make_figure_1a(exm_basin, example_id, data_dir)
    save_figure(fig, output_dir, '1a')
    
    # Figure 1b-d: stream network of an example basin
    fig = make_figure_1bd(example_id, giuh_df,data_dir)
    save_figure(fig, output_dir, '1b-d')
    
    # Figure 2: GIUH sensitivity and peak elasticities
    fig = make_figure_2(station, giuh_df, example_id)
    save_figure(fig, output_dir, 2)

    # Figure 3: Spatial patterns and celerity relationships
    fig = make_figure_3(station, usa)
    save_figure(fig, output_dir, 3)

    # Figure 4: Celerity sensitivity experiments
    fig = make_figure_4(station, giuh_df, example_id)
    save_figure(fig, output_dir, 4)

    # Figure 5: Celerity elasticities and drainage area
    fig = make_figure_5(station)
    save_figure(fig, output_dir, 5)

    # Figure 6: Hillslope and channel response times
    fig = make_figure_6(station, example_id, data_dir)
    save_figure(fig, output_dir, 6)

    print("All figures generated successfully.")

if __name__ == "__main__":
    main()




