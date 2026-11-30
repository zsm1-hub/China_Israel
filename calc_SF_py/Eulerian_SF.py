#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import numpy as np

# corr-FFT
def _check_uv(u, v):
    u = np.asarray(u, dtype=np.float64)
    v = np.asarray(v, dtype=np.float64)
    if u.ndim != 2 or v.ndim != 2 or u.shape != v.shape:
        raise ValueError("u和v必须是形状相同的二维数组")
    return u, v

def _periodic_corr(a, b):
    return np.fft.fftshift(np.fft.ifft2(np.fft.fft2(a) * np.conj(np.fft.fft2(b))).real / a.size)

def calc_sf3_periodic(u, v):
    u, v = _check_uv(u, v)
    ny, nx = u.shape
    if ny != nx:
        raise ValueError("周期版本要求方形区域")
    if ny % 2 != 0:
        raise ValueError("周期版本要求网格点数为偶数")
    if not np.all(np.isfinite(u)) or not np.all(np.isfinite(v)):
        raise ValueError("周期版本不允许u或v包含NaN/Inf")

    u2, v2, uv = u**2, v**2, u*v
    Cu_uu, Cuu_u = _periodic_corr(u, u2), _periodic_corr(u2, u)
    Cv_vv, Cvv_v = _periodic_corr(v, v2), _periodic_corr(v2, v)
    Cuv_u, Cuv_v = _periodic_corr(uv, u), _periodic_corr(uv, v)
    Cu_uv, Cv_uv = _periodic_corr(u, uv), _periodic_corr(v, uv)
    Cuu_v, Cvv_u = _periodic_corr(u2, v), _periodic_corr(v2, u)
    Cv_uu, Cu_vv = _periodic_corr(v, u2), _periodic_corr(u, v2)

    Suuu = 3*Cu_uu - 3*Cuu_u
    Svvv = 3*Cv_vv - 3*Cvv_v
    Svuu = 2*Cu_uv - 2*Cuv_u - Cuu_v + Cv_uu
    Suvv = 2*Cv_uv - 2*Cuv_v - Cvv_u + Cu_vv

    lag_y = np.arange(-ny//2, ny//2)
    lag_x = np.arange(-nx//2, nx//2)
    Y, X = np.meshgrid(lag_y, lag_x, indexing="ij")
    R = np.hypot(X, Y)
    c = np.divide(X, R, out=np.zeros_like(R, dtype=float), where=R > 0)
    s = np.divide(Y, R, out=np.zeros_like(R, dtype=float), where=R > 0)

    S3L = c**3*Suuu + 3*c**2*s*Svuu + 3*c*s**2*Suvv + s**3*Svvv
    S3T = s**2*c*Suuu + (s**3-2*s*c**2)*Svuu + (c**3-2*c*s**2)*Suvv + s*c**2*Svvv
    S3L[R == 0] = np.nan
    S3T[R == 0] = np.nan
    return S3L, S3T, X, Y

def _linear_corr(Fa, Fb, pair_count):
    numerator = np.fft.fftshift(np.fft.ifft2(Fa * np.conj(Fb)).real)
    result = np.full(numerator.shape, np.nan)
    valid = pair_count >= 1
    result[valid] = numerator[valid] / pair_count[valid]
    return result

def calc_sf3_nonperiodic(u, v):
    u, v = _check_uv(u, v)
    valid = np.isfinite(u) & np.isfinite(v)
    u0 = np.where(valid, u, 0.0)
    v0 = np.where(valid, v, 0.0)
    one = valid.astype(float)

    ny, nx = u.shape
    fft_shape = (2*ny-1, 2*nx-1)
    fft = lambda a: np.fft.fft2(a, s=fft_shape)

    F1 = fft(one)
    Fu, Fv = fft(u0), fft(v0)
    Fu2, Fv2, Fuv = fft(u0**2), fft(v0**2), fft(u0*v0)
    Fu3, Fv3 = fft(u0**3), fft(v0**3)
    Fvu2, Fuv2 = fft(v0*u0**2), fft(u0*v0**2)

    pair_count = np.fft.fftshift(np.fft.ifft2(F1*np.conj(F1)).real)
    pair_count = np.rint(np.maximum(pair_count, 0)).astype(np.int64)
    C = lambda Fa, Fb: _linear_corr(Fa, Fb, pair_count)

    Suuu = C(Fu3,F1) - 3*C(Fu2,Fu) + 3*C(Fu,Fu2) - C(F1,Fu3)
    Svvv = C(Fv3,F1) - 3*C(Fv2,Fv) + 3*C(Fv,Fv2) - C(F1,Fv3)
    Svuu = C(Fvu2,F1) - 2*C(Fuv,Fu) + C(Fv,Fu2) - C(Fu2,Fv) + 2*C(Fu,Fuv) - C(F1,Fvu2)
    Suvv = C(Fuv2,F1) - 2*C(Fuv,Fv) + C(Fu,Fv2) - C(Fv2,Fu) + 2*C(Fv,Fuv) - C(F1,Fuv2)

    lag_y = np.arange(-(ny-1), ny)
    lag_x = np.arange(-(nx-1), nx)
    Y, X = np.meshgrid(lag_y, lag_x, indexing="ij")
    R = np.hypot(X, Y)
    c = np.divide(X, R, out=np.zeros_like(R, dtype=float), where=R > 0)
    s = np.divide(Y, R, out=np.zeros_like(R, dtype=float), where=R > 0)

    S3L = c**3*Suuu + 3*c**2*s*Svuu + 3*c*s**2*Suvv + s**3*Svvv
    S3T = s**2*c*Suuu + (s**3-2*s*c**2)*Svuu + (c**3-2*c*s**2)*Suvv + s*c**2*Svvv
    invalid = (R == 0) | (pair_count < 1)
    S3L[invalid] = np.nan
    S3T[invalid] = np.nan
    return S3L, S3T, pair_count, X, Y

# radial average

def calc_radial_periodic(S3L_map, S3T_map, xscale, dr=1.0):
    S3L_map = np.asarray(S3L_map, dtype=float)
    S3T_map = np.asarray(S3T_map, dtype=float)
    ny, nx = S3L_map.shape

    lag_y = np.arange(-ny//2, ny//2) if ny % 2 == 0 else np.arange(-(ny//2), ny//2+1)
    lag_x = np.arange(-nx//2, nx//2) if nx % 2 == 0 else np.arange(-(nx//2), nx//2+1)
    Y, X = np.meshgrid(lag_y, lag_x, indexing="ij")
    R = np.hypot(X, Y)

    r_edges = np.arange(0, R.max()+dr, dr)
    r_centers = 0.5*(r_edges[:-1]+r_edges[1:])
    S3L_radial = np.full(r_centers.size, np.nan)
    S3T_radial = np.full(r_centers.size, np.nan)
    counts = np.zeros(r_centers.size, dtype=int)

    for i in range(r_centers.size):
        valid = (R >= r_edges[i]) & (R < r_edges[i+1]) & np.isfinite(S3L_map) & np.isfinite(S3T_map)
        counts[i] = np.count_nonzero(valid)
        if counts[i] > 0:
            S3L_radial[i] = np.mean(S3L_map[valid])
            S3T_radial[i] = np.mean(S3T_map[valid])

    keep = counts > 0
    r = r_centers[keep]*xscale
    S3L_radial = S3L_radial[keep]
    S3T_radial = S3T_radial[keep]
    return r, S3L_radial+S3T_radial, S3L_radial, S3T_radial, counts[keep]

def calc_radial_nonperiodic(S3L_map, S3T_map, pair_count, dx_mean, dy_mean, r_edges):
    S3L_map = np.asarray(S3L_map, dtype=float)
    S3T_map = np.asarray(S3T_map, dtype=float)
    pair_count = np.asarray(pair_count, dtype=float)
    r_edges = np.asarray(r_edges, dtype=float)

    ny_lag, nx_lag = S3L_map.shape
    if ny_lag % 2 != 1 or nx_lag % 2 != 1:
        raise ValueError("非周期位移图必须具有奇数尺寸")

    lag_y = np.arange(-(ny_lag//2), ny_lag//2+1)*dy_mean
    lag_x = np.arange(-(nx_lag//2), nx_lag//2+1)*dx_mean
    Y, X = np.meshgrid(lag_y, lag_x, indexing="ij")
    R = np.hypot(X, Y)

    n_bins = len(r_edges)-1
    r = np.sqrt(r_edges[:-1]*r_edges[1:])
    S3L_radial = np.full(n_bins, np.nan)
    S3T_radial = np.full(n_bins, np.nan)
    radial_pair_count = np.zeros(n_bins)
    radial_direction_count = np.zeros(n_bins, dtype=int)

    for i in range(n_bins):
        shell = (R >= r_edges[i]) & (R < r_edges[i+1]) if i < n_bins-1 else (R >= r_edges[i]) & (R <= r_edges[i+1])
        valid = shell & np.isfinite(S3L_map) & np.isfinite(S3T_map) & np.isfinite(pair_count) & (pair_count > 0)
        radial_direction_count[i] = np.count_nonzero(valid)

        if radial_direction_count[i] == 0:
            continue

        weights = pair_count[valid]
        total_pairs = np.sum(weights)
        radial_pair_count[i] = total_pairs

        if total_pairs > 0:
            S3L_radial[i] = np.sum(S3L_map[valid]*weights)/total_pairs
            S3T_radial[i] = np.sum(S3T_map[valid]*weights)/total_pairs

    SF3 = S3L_radial+S3T_radial
    return r, SF3, S3L_radial, S3T_radial, radial_pair_count, radial_direction_count

import numpy as np

def _check_uv(u, v):
    u, v = np.asarray(u, dtype=float), np.asarray(v, dtype=float)
    if u.ndim != 2 or v.ndim != 2 or u.shape != v.shape: raise ValueError("u和v必须是相同形状的二维数组(ny,nx)")
    return u, v

def advection_periodic(u, v, dx, dy):
    dudx = (np.roll(u, -1, 1) - np.roll(u, 1, 1))/(2*dx)
    dudy = (np.roll(u, -1, 0) - np.roll(u, 1, 0))/(2*dy)
    dvdx = (np.roll(v, -1, 1) - np.roll(v, 1, 1))/(2*dx)
    dvdy = (np.roll(v, -1, 0) - np.roll(v, 1, 0))/(2*dy)
    return u*dudx + v*dudy, u*dvdx + v*dvdy

def advection_nonperiodic(u, v, dx, dy):
    dudx, dudy = np.gradient(u, dx, axis=1, edge_order=2), np.gradient(u, dy, axis=0, edge_order=2)
    dvdx, dvdy = np.gradient(v, dx, axis=1, edge_order=2), np.gradient(v, dy, axis=0, edge_order=2)
    return u*dudx + v*dudy, u*dvdx + v*dvdy

def periodic_corr(a, b):
    return np.fft.fftshift(np.fft.ifft2(np.fft.fft2(a)*np.conj(np.fft.fft2(b))).real/a.size)

def calc_asf_periodic(u, v, dx, dy):
    u, v = _check_uv(u, v)
    if not np.all(np.isfinite(u)) or not np.all(np.isfinite(v)): raise ValueError("周期版本不允许NaN或Inf")
    ny, nx = u.shape
    Ax, Ay = advection_periodic(u, v, dx, dy)
    C_Au = periodic_corr(Ax, u) + periodic_corr(Ay, v)
    C_uA = periodic_corr(u, Ax) + periodic_corr(v, Ay)
    ASF = 2*np.mean(Ax*u + Ay*v) - C_Au - C_uA
    lag_y, lag_x = np.arange(-(ny//2), ny-ny//2)*dy, np.arange(-(nx//2), nx-nx//2)*dx
    Y, X = np.meshgrid(lag_y, lag_x, indexing="ij")
    ASF[(X == 0) & (Y == 0)] = 0
    return ASF, X, Y

def linear_corr(Fa, Fb, pair_count):
    numerator = np.fft.fftshift(np.fft.ifft2(Fa*np.conj(Fb)).real)
    result = np.full(numerator.shape, np.nan)
    valid = pair_count > 0
    result[valid] = numerator[valid]/pair_count[valid]
    return result

def calc_asf_nonperiodic(u, v, dx, dy):
    u, v = _check_uv(u, v)
    valid = np.isfinite(u) & np.isfinite(v)
    u0, v0 = np.where(valid, u, 0.0), np.where(valid, v, 0.0)
    Ax, Ay = advection_nonperiodic(u0, v0, dx, dy)
    valid &= np.isfinite(Ax) & np.isfinite(Ay)
    u0, v0, Ax, Ay = np.where(valid, u0, 0), np.where(valid, v0, 0), np.where(valid, Ax, 0), np.where(valid, Ay, 0)
    ny, nx = u.shape
    shape = (2*ny-1, 2*nx-1)
    fft = lambda a: np.fft.fft2(a, s=shape)
    one, q = valid.astype(float), Ax*u0 + Ay*v0
    F1, Fu, Fv, FAx, FAy, Fq = fft(one), fft(u0), fft(v0), fft(Ax), fft(Ay), fft(q)
    pair_count = np.rint(np.maximum(np.fft.fftshift(np.fft.ifft2(F1*np.conj(F1)).real), 0)).astype(int)
    ASF = linear_corr(Fq, F1, pair_count) + linear_corr(F1, Fq, pair_count)
    ASF -= linear_corr(FAx, Fu, pair_count) + linear_corr(FAy, Fv, pair_count)
    ASF -= linear_corr(Fu, FAx, pair_count) + linear_corr(Fv, FAy, pair_count)
    lag_y, lag_x = np.arange(-(ny-1), ny)*dy, np.arange(-(nx-1), nx)*dx
    Y, X = np.meshgrid(lag_y, lag_x, indexing="ij")
    ASF[pair_count < 1] = np.nan
    ASF[(X == 0) & (Y == 0)] = 0
    return ASF, pair_count, X, Y

def radial_average_asf(ASF, X, Y, r_edges, pair_count=None):
    R = np.hypot(X, Y)
    r_edges = np.asarray(r_edges)
    r = 0.5*(r_edges[:-1] + r_edges[1:])
    ASF_radial = np.full(len(r), np.nan)
    counts = np.zeros(len(r), dtype=int)
    weights = np.ones_like(ASF) if pair_count is None else np.asarray(pair_count, dtype=float)
    for i in range(len(r)):
        mask = (R >= r_edges[i]) & (R < r_edges[i+1]) & np.isfinite(ASF) & (weights > 0)
        counts[i] = np.count_nonzero(mask)
        if counts[i] > 0: ASF_radial[i] = np.sum(ASF[mask]*weights[mask])/np.sum(weights[mask])
    return r, ASF_radial, counts

from scipy.special import j1

def asf_to_flux(r, ASF_radial, K):
    r, ASF_radial, K = np.asarray(r), np.asarray(ASF_radial), np.asarray(K)
    valid = np.isfinite(r) & np.isfinite(ASF_radial)
    r0, asf0 = r[valid], ASF_radial[valid]
    order = np.argsort(r0)
    r0, asf0 = r0[order], asf0[order]
    return np.asarray([-0.5*k*np.trapz(asf0*j1(k*r0), r0) for k in K])

def flux_to_bin_transfer(K, Pi, axis=-1):
    """
    由谱通量Pi(K)计算相邻波数区间中的积分transfer：

        T(K) dK ≈ Pi(K_i) - Pi(K_{i+1})

    Parameters
    ----------
    K : array-like, shape (nK,)
        角波数。
    Pi : array-like
        谱通量。指定axis的长度必须等于len(K)。
    axis : int
        Pi中对应波数的维度，默认最后一维。

    Returns
    -------
    Kmid : ndarray, shape (nK-1,)
        相邻波数点的几何中心。
    scale_mid : ndarray, shape (nK-1,)
        对应尺度2*pi/Kmid。
    Tdk : ndarray
        波数区间积分transfer，波数维长度为nK-1。
    """
    K = np.asarray(K, dtype=float).ravel()
    Pi = np.asarray(Pi, dtype=float)

    if Pi.shape[axis] != len(K):
        raise ValueError("Pi的波数维长度必须等于len(K)")

    order = np.argsort(K)
    Ks = K[order]
    Pi_sorted = np.take(Pi, order, axis=axis)

    if np.any(Ks <= 0):
        raise ValueError("K必须全部为正值")

    Kmid = np.sqrt(Ks[:-1]*Ks[1:])
    scale_mid = 2*np.pi/Kmid
    Tdk = np.take(Pi_sorted, np.arange(len(Ks)-1), axis=axis)-np.take(Pi_sorted, np.arange(1, len(Ks)), axis=axis)

    return Kmid, scale_mid, Tdk

