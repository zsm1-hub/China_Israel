#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import numpy as np
import pandas as pd
import xarray as xr
from scipy.signal import welch
import os
import matplotlib.pyplot as plt
from scipy.spatial.distance import pdist
from tqdm.auto import tqdm

def calculate_lifetime(ds):
    time = ds["time"].values
    valid = np.isfinite(ds["u"].values) & np.isfinite(ds["v"].values)
    lifetime_days = np.full(ds.sizes["drifter"],np.nan)
    valid_samples = valid.sum(axis=0)

    for j in range(ds.sizes["drifter"]):
        idx = np.where(valid[:,j])[0]
        if len(idx) >= 2:
            lifetime_days[j] = (time[idx[-1]]-time[idx[0]])/np.timedelta64(1,"D")
        elif len(idx) == 1:
            lifetime_days[j] = 0.0

    return lifetime_days,valid_samples

def continuous_segments(valid):
    padded = np.r_[False,valid,False]
    change = np.diff(padded.astype(int))
    starts = np.where(change == 1)[0]
    ends = np.where(change == -1)[0]
    return list(zip(starts,ends))

def calculate_rotary_spectra(ds,minimum_segment_days=30.0,nperseg_days=14.0,overlap_fraction=0.5):
    time = ds["time"].values
    dt_seconds = float(np.median(np.diff(time)/np.timedelta64(1,"s")))
    samples_per_day = 86400.0/dt_seconds
    minimum_samples = int(np.ceil(minimum_segment_days*samples_per_day))
    nperseg = int(np.round(nperseg_days*samples_per_day))
    noverlap = int(np.round(overlap_fraction*nperseg))

    frequency_reference = None
    cw_all = []
    ccw_all = []
    drifter_records = []
    segment_start = []
    segment_end = []

    for j in range(ds.sizes["drifter"]):
        u = ds["u"].values[:,j]
        v = ds["v"].values[:,j]
        valid = np.isfinite(u) & np.isfinite(v)

        for i0,i1 in continuous_segments(valid):
            if i1-i0 < minimum_samples:
                continue

            z = u[i0:i1]+1j*v[i0:i1]
            current_nperseg = min(nperseg,len(z))
            current_noverlap = min(noverlap,current_nperseg-1)

            frequency,psd = welch(
                z,
                fs=1.0/dt_seconds,
                window="hann",
                nperseg=current_nperseg,
                noverlap=current_noverlap,
                detrend="linear",
                return_onesided=False,
                scaling="density"
            )

            frequency = np.fft.fftshift(frequency)*86400.0
            psd = np.fft.fftshift(psd).real/86400.0

            positive = frequency > 0
            negative = frequency < 0

            f_positive = frequency[positive]
            ccw = psd[positive]
            f_negative = -frequency[negative][::-1]
            cw = psd[negative][::-1]

            n = min(len(f_positive),len(f_negative))
            f_positive = f_positive[:n]
            cw = cw[:n]
            ccw = ccw[:n]

            if frequency_reference is None:
                frequency_reference = f_positive

            if len(f_positive) != len(frequency_reference):
                continue
            if not np.allclose(f_positive,frequency_reference):
                continue

            cw_all.append(cw)
            ccw_all.append(ccw)
            drifter_records.append(str(ds["drifter"].values[j]))
            segment_start.append(time[i0])
            segment_end.append(time[i1-1])

    if len(cw_all) == 0:
        raise ValueError(
            "没有找到满足最短连续记录要求的drifter。"
            "可减小minimum_segment_days。"
        )

    cw_all = np.asarray(cw_all)
    ccw_all = np.asarray(ccw_all)

    return xr.Dataset(
        data_vars={
            "CW":(("record","frequency"),cw_all),
            "CCW":(("record","frequency"),ccw_all),
            "CW_mean":("frequency",np.nanmean(cw_all,axis=0)),
            "CCW_mean":("frequency",np.nanmean(ccw_all,axis=0)),
            "CW_median":("frequency",np.nanmedian(cw_all,axis=0)),
            "CCW_median":("frequency",np.nanmedian(ccw_all,axis=0)),
            "CW_low":("frequency",np.nanpercentile(cw_all,5,axis=0)),
            "CW_high":("frequency",np.nanpercentile(cw_all,95,axis=0)),
            "CCW_low":("frequency",np.nanpercentile(ccw_all,5,axis=0)),
            "CCW_high":("frequency",np.nanpercentile(ccw_all,95,axis=0))
        },
        coords={
            "record":np.arange(len(cw_all)),
            "frequency":(
                "frequency",
                frequency_reference,
                {"units":"cycles per day"}
            ),
            "record_drifter":("record",np.asarray(drifter_records,dtype=str)),
            "segment_start":("record",np.asarray(segment_start)),
            "segment_end":("record",np.asarray(segment_end))
        },
        attrs={
            "time_start":str(time_start),
            "time_end":str(time_end),
            "minimum_lifetime_days":minimum_lifetime_days,
            "minimum_segment_days":minimum_segment_days,
            "nperseg_days":nperseg_days,
            "overlap_fraction":overlap_fraction,
            "complex_velocity":"u+i*v",
            "positive_frequency":"counterclockwise",
            "negative_frequency":"clockwise"
        }
    )

### frequency spec
def detrend_linear(x):
    n = len(x)
    index = np.arange(n,dtype=float)
    coefficient = np.polyfit(index,x,1)
    return x-np.polyval(coefficient,index)
def contiguous_segments(valid):
    idx = np.flatnonzero(valid)
    if idx.size == 0:
        return []
    breaks = np.where(np.diff(idx)>1)[0]+1
    return np.split(idx,breaks)

def segmented_frequency_psd(x,dt_seconds,segment_days=14.0,overlap=0.5,window="hann"):
    x = np.asarray(x,dtype=float)
    fs = 1.0/dt_seconds
    nperseg = int(round(segment_days*86400.0/dt_seconds))
    noverlap = int(round(overlap*nperseg))
    step = nperseg-noverlap

    if nperseg<4:
        raise ValueError("segment_days对应的采样点数太少")
    if not 0<=overlap<1:
        raise ValueError("overlap必须满足0 <= overlap < 1")

    if window=="hann":
        win = np.hanning(nperseg)
    elif window=="boxcar":
        win = np.ones(nperseg)
    else:
        raise ValueError("window只能是'hann'或'boxcar'")

    win_power = np.sum(win**2)
    frequency_hz = np.fft.rfftfreq(nperseg,d=dt_seconds)
    spectra = []

    for indices in contiguous_segments(np.isfinite(x)):
        if len(indices)<nperseg:
            continue

        for start in range(0,len(indices)-nperseg+1,step):
            selected = indices[start:start+nperseg]
            if np.any(np.diff(selected)!=1):
                continue

            xs = detrend_linear(x[selected])
            X = np.fft.rfft(xs*win)

            # 单边功率谱密度，初始单位为x^2 Hz^-1
            psd = np.abs(X)**2/(fs*win_power)

            if nperseg%2==0:
                psd[1:-1] *= 2.0
            else:
                psd[1:] *= 2.0

            spectra.append(psd)

    if not spectra:
        return None

    # Hz -> cpd，同时PSD从Hz^-1转换成cpd^-1
    frequency_cpd = frequency_hz*86400.0
    psd_cpd = np.mean(spectra,axis=0)/86400.0

    return frequency_cpd,psd_cpd,len(spectra)

def calculate_frequency_spectra(ds,segment_days=14.0,overlap=0.5,window="hann"):
    time = ds["time"].values
    dt_seconds = float(np.median(np.diff(time)/np.timedelta64(1,"s")))

    Su_all,Sv_all,used_drifters,segment_counts = [],[],[],[]
    frequency = None

    for j in range(ds.sizes["drifter"]):
        result_u = segmented_frequency_psd(
            ds["u"].values[:,j],dt_seconds,
            segment_days=segment_days,overlap=overlap,window=window
        )
        result_v = segmented_frequency_psd(
            ds["v"].values[:,j],dt_seconds,
            segment_days=segment_days,overlap=overlap,window=window
        )

        if result_u is None or result_v is None:
            continue

        frequency_u,Su,nseg_u = result_u
        frequency_v,Sv,nseg_v = result_v

        if not np.array_equal(frequency_u,frequency_v):
            raise ValueError("u和v的频率轴不一致")

        frequency = frequency_u
        Su_all.append(Su)
        Sv_all.append(Sv)
        used_drifters.append(j)
        segment_counts.append(min(nseg_u,nseg_v))

    if not Su_all:
        raise ValueError("没有轨迹包含足够长的连续数据段")

    Su_all = np.asarray(Su_all)
    Sv_all = np.asarray(Sv_all)
    E_all = 0.5*(Su_all+Sv_all)

    # 去掉频率为0的点，便于log坐标绘图
    positive = frequency>0

    ds_frequency = xr.Dataset(
        data_vars={
            "Su":(
                ("drifter_used","frequency"),
                Su_all[:,positive],
                {"long_name":"Zonal velocity frequency spectrum","units":"m2 s-2 cpd-1"}
            ),
            "Sv":(
                ("drifter_used","frequency"),
                Sv_all[:,positive],
                {"long_name":"Meridional velocity frequency spectrum","units":"m2 s-2 cpd-1"}
            ),
            "E":(
                ("drifter_used","frequency"),
                E_all[:,positive],
                {"long_name":"Horizontal kinetic energy frequency spectrum","units":"m2 s-2 cpd-1"}
            ),
            "segment_count":(
                "drifter_used",
                np.asarray(segment_counts),
                {"long_name":"Number of FFT segments"}
            )
        },
        coords={
            "frequency":(
                "frequency",
                frequency[positive],
                {"long_name":"Frequency","units":"cycles per day"}
            ),
            "drifter_used":(
                "drifter_used",
                np.asarray(used_drifters)
            )
        },
        attrs={
            "method":"Overlapping segmented FFT periodogram",
            "segment_days":float(segment_days),
            "overlap_fraction":float(overlap),
            "window":window,
            "sampling_interval_seconds":dt_seconds
        }
    )

    return ds_frequency


######### Lagrangian filtering
from scipy.signal import butter,sosfiltfilt

def lagrangian_lowpass_decomposition(ds,cutoff_cpd,order=4):
    time = ds["time"].values
    dt_seconds = float(np.median(np.diff(time)/np.timedelta64(1,"s")))
    fs_cpd = 86400.0/dt_seconds
    nyquist_cpd = fs_cpd/2.0

    if not 0<cutoff_cpd<nyquist_cpd:
        raise ValueError(f"cutoff_cpd必须满足0 < cutoff < {nyquist_cpd:.3f} cpd")

    sos = butter(order,cutoff_cpd,btype="lowpass",fs=fs_cpd,output="sos")
    u_original = np.asarray(ds["u"].values,dtype=float)
    v_original = np.asarray(ds["v"].values,dtype=float)
    u_lowpass = np.full(u_original.shape,np.nan)
    v_lowpass = np.full(v_original.shape,np.nan)

    for j in range(ds.sizes["drifter"]):
        u = u_original[:,j]
        v = v_original[:,j]
        valid = np.isfinite(u) & np.isfinite(v)

        for idx in contiguous_segments(valid):
            try:
                u_lowpass[idx,j] = sosfiltfilt(sos,u[idx])
                v_lowpass[idx,j] = sosfiltfilt(sos,v[idx])
            except ValueError:
                continue

    u_highpass = np.where(np.isfinite(u_lowpass),u_original-u_lowpass,np.nan)
    v_highpass = np.where(np.isfinite(v_lowpass),v_original-v_lowpass,np.nan)

    ds_filtered = ds.copy()
    velocity_units = ds["u"].attrs.get("units","m s-1")
    ds_filtered["u_lowpass"] = (ds["u"].dims,u_lowpass,{"long_name":"Lagrangian low-pass zonal velocity","units":velocity_units})
    ds_filtered["v_lowpass"] = (ds["v"].dims,v_lowpass,{"long_name":"Lagrangian low-pass meridional velocity","units":velocity_units})
    ds_filtered["u_highpass"] = (ds["u"].dims,u_highpass,{"long_name":"Lagrangian high-frequency zonal velocity residual","units":velocity_units})
    ds_filtered["v_highpass"] = (ds["v"].dims,v_highpass,{"long_name":"Lagrangian high-frequency meridional velocity residual","units":velocity_units})
    ds_filtered.attrs["filter_method"] = "zero-phase Butterworth low-pass using sosfiltfilt"
    ds_filtered.attrs["highpass_definition"] = "original minus lowpass"
    ds_filtered.attrs["lowpass_cutoff_cpd"] = float(cutoff_cpd)
    ds_filtered.attrs["filter_order_single_pass"] = int(order)
    ds_filtered.attrs["filter_order_effective"] = int(2*order)
    ds_filtered.attrs["sampling_frequency_cpd"] = float(fs_cpd)
    ds_filtered.attrs["trajectory_filtering"] = "lon and lat retained without filtering"
    return ds_filtered

def lagrangian_bandpass(ds,frequency_band_cpd,order=6):
    time = ds["time"].values
    dt_seconds = float(np.median(np.diff(time)/np.timedelta64(1,"s")))
    fs_cpd = 86400/dt_seconds
    fmin,fmax = frequency_band_cpd

    if not 0<fmin<fmax<fs_cpd/2:
        raise ValueError(f"频率范围必须满足0 < fmin < fmax < {fs_cpd/2:.3f} cpd")

    sos = butter(order,[fmin,fmax],btype="bandpass",fs=fs_cpd,output="sos")
    u_bandpass = np.full(ds["u"].shape,np.nan)
    v_bandpass = np.full(ds["v"].shape,np.nan)

    for j in range(ds.sizes["drifter"]):
        u = ds["u"].values[:,j]
        v = ds["v"].values[:,j]
        valid = np.isfinite(u) & np.isfinite(v)

        for idx in contiguous_segments(valid):
            try:
                u_bandpass[idx,j] = sosfiltfilt(sos,u[idx])
                v_bandpass[idx,j] = sosfiltfilt(sos,v[idx])
            except ValueError:
                continue

    ds_bandpass = ds.copy()
    units = ds["u"].attrs.get("units","m s-1")
    ds_bandpass["u_inertial"] = (ds["u"].dims,u_bandpass,{"units":units})
    ds_bandpass["v_inertial"] = (ds["v"].dims,v_bandpass,{"units":units})
    ds_bandpass.attrs["bandpass_frequency_min_cpd"] = float(fmin)
    ds_bandpass.attrs["bandpass_frequency_max_cpd"] = float(fmax)
    ds_bandpass.attrs["bandpass_period_min_days"] = float(1/fmax)
    ds_bandpass.attrs["bandpass_period_max_days"] = float(1/fmin)
    ds_bandpass.attrs["filter_order"] = int(order)
    return ds_bandpass

def integrate_displacement(time,u,v):
    time = np.asarray(time)
    u = np.asarray(u,dtype=float)
    v = np.asarray(v,dtype=float)
    x = np.zeros(len(time),dtype=float)
    y = np.zeros(len(time),dtype=float)

    for i in range(1,len(time)):
        dt = float((time[i]-time[i-1])/np.timedelta64(1,"s"))
        x[i] = x[i-1]+0.5*(u[i-1]+u[i])*dt
        y[i] = y[i-1]+0.5*(v[i-1]+v[i])*dt

    return x,y

def displacement_to_lonlat(x,y,lon0,lat0):
    earth_radius = 6371000.0
    lat = lat0+np.rad2deg(y/earth_radius)
    lon = lon0+np.rad2deg(x/(earth_radius*np.cos(np.deg2rad(lat0))))
    return lon,lat

### spectrum after filtering 

def segmented_three_ke_spectra(u,v,u_low,v_low,u_high,v_high,dt_seconds,segment_days=14,overlap=0.5):
    arrays = [np.asarray(a,dtype=float) for a in [u,v,u_low,v_low,u_high,v_high]]
    nperseg = int(round(segment_days*86400/dt_seconds))
    step = nperseg-int(round(overlap*nperseg))

    if nperseg<4 or step<1:
        raise ValueError("segment_days或overlap设置不合理")

    window = np.hanning(nperseg)
    fs_hz = 1/dt_seconds
    window_power = np.sum(window**2)
    frequency_hz = np.fft.rfftfreq(nperseg,d=dt_seconds)
    spectra_original,spectra_low,spectra_high = [],[],[]

    valid = np.logical_and.reduce([np.isfinite(a) for a in arrays])

    for idx in contiguous_segments(valid):
        if len(idx)<nperseg:
            continue

        for start in range(0,len(idx)-nperseg+1,step):
            selected = idx[start:start+nperseg]
            segment_spectra = []

            for a in arrays:
                x = a[selected].copy()
                coordinate = np.arange(nperseg)
                x -= np.polyval(np.polyfit(coordinate,x,1),coordinate)
                transform = np.fft.rfft(x*window)
                psd = np.abs(transform)**2/(fs_hz*window_power)

                if nperseg%2==0:
                    psd[1:-1] *= 2
                else:
                    psd[1:] *= 2

                segment_spectra.append(psd)

            Su,Sv,Su_low,Sv_low,Su_high,Sv_high = segment_spectra
            spectra_original.append(0.5*(Su+Sv))
            spectra_low.append(0.5*(Su_low+Sv_low))
            spectra_high.append(0.5*(Su_high+Sv_high))

    if not spectra_original:
        return None

    frequency_cpd = frequency_hz*86400
    conversion = 1/86400

    return {
        "frequency":frequency_cpd,
        "original":np.mean(spectra_original,axis=0)*conversion,
        "lowpass":np.mean(spectra_low,axis=0)*conversion,
        "highpass":np.mean(spectra_high,axis=0)*conversion,
        "segment_count":len(spectra_original)
    }

def calculate_all_filtered_spectra(ds,segment_days=14,overlap=0.5):
    dt_seconds = float(np.median(np.diff(ds.time.values)/np.timedelta64(1,"s")))
    original_all,low_all,high_all,drifters_used,segment_counts = [],[],[],[],[]
    frequency = None

    for j in range(ds.sizes["drifter"]):
        result = segmented_three_ke_spectra(
            ds["u"].values[:,j],ds["v"].values[:,j],
            ds["u_lowpass"].values[:,j],ds["v_lowpass"].values[:,j],
            ds["u_highpass"].values[:,j],ds["v_highpass"].values[:,j],
            dt_seconds,segment_days=segment_days,overlap=overlap
        )

        if result is None:
            continue

        frequency = result["frequency"]
        original_all.append(result["original"])
        low_all.append(result["lowpass"])
        high_all.append(result["highpass"])
        drifters_used.append(j)
        segment_counts.append(result["segment_count"])

    if not original_all:
        raise ValueError("没有足够长的连续记录用于频谱计算")

    positive = frequency>0

    return xr.Dataset(
        data_vars={
            "E_original":(("drifter_used","frequency"),np.asarray(original_all)[:,positive]),
            "E_lowpass":(("drifter_used","frequency"),np.asarray(low_all)[:,positive]),
            "E_highpass":(("drifter_used","frequency"),np.asarray(high_all)[:,positive]),
            "segment_count":("drifter_used",np.asarray(segment_counts))
        },
        coords={
            "frequency":("frequency",frequency[positive],{"units":"cycles per day"}),
            "drifter_used":("drifter_used",np.asarray(drifters_used))
        },
        attrs={
            "method":"Overlapping segmented FFT periodogram",
            "segment_days":float(segment_days),
            "overlap_fraction":float(overlap),
            "sampling_interval_seconds":dt_seconds,
            "spectrum_units":"m2 s-2 cpd-1"
        }
    )
################ check pairs
def calculate_pairs_at_time(lon_t,lat_t,u_t,v_t,time_index,r_edges):
    good = np.isfinite(lon_t) & np.isfinite(lat_t) & np.isfinite(u_t) & np.isfinite(v_t)
    ids = np.flatnonzero(good)

    if ids.size < 2:
        return None

    lon_g = lon_t[ids]
    lat_g = lat_t[ids]
    u_g = u_t[ids]
    v_g = v_t[ids]

    ii,jj = np.triu_indices(ids.size,k=1)

    dlon = lon_g[ii]-lon_g[jj]
    dlat = lat_g[ii]-lat_g[jj]
    mean_lat = 0.5*(lat_g[ii]+lat_g[jj])

    dx_degree = dlon*np.cos(np.deg2rad(mean_lat))
    dy_degree = dlat
    distance = 111321.0*np.hypot(dx_degree,dy_degree)

    nonzero = np.isfinite(distance) & (distance > 0.0)
    if not np.any(nonzero):
        return None

    ii = ii[nonzero]
    jj = jj[nonzero]
    dx_degree = dx_degree[nonzero]
    dy_degree = dy_degree[nonzero]
    distance = distance[nonzero]

    rx = dx_degree/np.hypot(dx_degree,dy_degree)
    ry = dy_degree/np.hypot(dx_degree,dy_degree)

    du = u_g[ii]-u_g[jj]
    dv = v_g[ii]-v_g[jj]

    dul = du*rx+dv*ry
    dut = dv*rx-du*ry

    midpoint_lon = 0.5*(lon_g[ii]+lon_g[jj])
    midpoint_lat = 0.5*(lat_g[ii]+lat_g[jj])
    angle = np.mod(np.arctan2(ry,rx),np.pi)
    sf3_sample = dul**3+dul*dut**2
    radial_bin = np.digitize(distance,r_edges)-1

    keep = (
        np.isfinite(dul)
        & np.isfinite(dut)
        & np.isfinite(midpoint_lon)
        & np.isfinite(midpoint_lat)
        & (radial_bin >= 0)
        & (radial_bin < len(r_edges)-1)
    )

    if not np.any(keep):
        return None

    return {
        "time_index":np.full(np.count_nonzero(keep),time_index,dtype=np.int32),
        "distance":distance[keep],
        "dul":dul[keep],
        "dut":dut[keep],
        "angle":angle[keep],
        "midpoint_lon":midpoint_lon[keep],
        "midpoint_lat":midpoint_lat[keep],
        "sf3_sample":sf3_sample[keep],
        "radial_bin":radial_bin[keep].astype(np.int16)
    }

def nearest_valid_bin(r,r_target,pair_count,minimum_pairs=100):
    valid_bins = np.where(pair_count >= minimum_pairs)[0]
    if valid_bins.size == 0:
        raise ValueError("没有满足minimum_pairs的距离bin")
    return valid_bins[np.argmin(np.abs(r[valid_bins]-r_target))]

def pdf_tail_diagnostic(dul,n_velocity_bins=101,quantile_limit=0.9995):
    dul = np.asarray(dul,dtype=float)
    dul = dul[np.isfinite(dul)]

    if dul.size < 10:
        raise ValueError("有效dul样本不足")

    vmax = np.quantile(np.abs(dul),quantile_limit)
    velocity_edges = np.linspace(-vmax,vmax,n_velocity_bins+1)
    velocity_center = 0.5*(velocity_edges[:-1]+velocity_edges[1:])
    pdf,_ = np.histogram(dul,bins=velocity_edges,density=True)
    weighted_pdf = velocity_center**3*pdf

    return velocity_center,pdf,weighted_pdf

def normalized_spatial_variability(local_moment,minimum_valid_blocks=8):
    nr,nblocks = local_moment.shape
    H = np.full(nr,np.nan)
    valid_block_count = np.zeros(nr,dtype=int)
    spatial_mean = np.full(nr,np.nan)
    spatial_std = np.full(nr,np.nan)
    spatial_rms = np.full(nr,np.nan)

    for ibin in range(nr):
        values = local_moment[ibin]
        values = values[np.isfinite(values)]
        valid_block_count[ibin] = values.size

        if values.size < minimum_valid_blocks:
            continue

        spatial_mean[ibin] = np.mean(values)
        spatial_std[ibin] = np.std(values,ddof=0)
        spatial_rms[ibin] = np.sqrt(np.mean(values**2))

        denominator = np.abs(spatial_mean[ibin])+spatial_rms[ibin]

        if denominator > 0:
            H[ibin] = spatial_std[ibin]/denominator

    return H,valid_block_count,spatial_mean,spatial_std,spatial_rms


