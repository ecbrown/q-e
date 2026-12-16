/*
 * aim_qe_h5.c — Canonical AIM HDF5 and periodic-grid exporter for Quantum ESPRESSO
 *
 * Pure ISO C17 (zero VLAs) + POSIX recursive pthread_mutex_t.
 * Copyright (C) 2026 Eric Brown; AIM periodic-grid mapping updated 2026-12-16.
 * SPDX-License-Identifier: MIT
 */

#define _POSIX_C_SOURCE 200809L

#include "aim_qe_h5.h"

#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __AIM_H5
#include <hdf5.h>
#endif

/* -------------------------------------------------------------------------
 * Process-Wide Recursive Mutex
 * ------------------------------------------------------------------------- */
static pthread_once_t g_aim_qe_h5_once = PTHREAD_ONCE_INIT;
static pthread_mutex_t g_aim_qe_h5_mu;

static void aim_qe_h5_init_mu(void)
{
    pthread_mutexattr_t attr;
    pthread_mutexattr_init(&attr);
    pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_RECURSIVE);
    pthread_mutex_init(&g_aim_qe_h5_mu, &attr);
    pthread_mutexattr_destroy(&attr);
}

void aim_qe_h5_lock(void)
{
    (void)pthread_once(&g_aim_qe_h5_once, aim_qe_h5_init_mu);
    (void)pthread_mutex_lock(&g_aim_qe_h5_mu);
}

void aim_qe_h5_unlock(void)
{
    (void)pthread_once(&g_aim_qe_h5_once, aim_qe_h5_init_mu);
    (void)pthread_mutex_unlock(&g_aim_qe_h5_mu);
}

/* -------------------------------------------------------------------------
 * Pure C17 SHA-256 for UPF Checksums
 * ------------------------------------------------------------------------- */
typedef struct aim_qe_sha256_ctx {
    uint32_t state[8];
    uint64_t bitlen;
    uint8_t data[64];
    size_t datalen;
} aim_qe_sha256_ctx;

static uint32_t rotr32(uint32_t x, uint32_t n)
{
    return (x >> n) | (x << (32u - n));
}

static void sha256_transform(aim_qe_sha256_ctx *ctx, const uint8_t block[64])
{
    static const uint32_t k[64] = {
        0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u, 0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
        0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u, 0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
        0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu, 0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
        0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u, 0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
        0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u, 0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
        0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u, 0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
        0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u, 0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
        0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u, 0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
    };
    uint32_t m[64];
    for (int i = 0; i < 16; ++i) {
        m[i] = ((uint32_t)block[i * 4] << 24) | ((uint32_t)block[i * 4 + 1] << 16) |
               ((uint32_t)block[i * 4 + 2] << 8) | ((uint32_t)block[i * 4 + 3]);
    }
    for (int i = 16; i < 64; ++i) {
        uint32_t s0 = rotr32(m[i - 15], 7u) ^ rotr32(m[i - 15], 18u) ^ (m[i - 15] >> 3);
        uint32_t s1 = rotr32(m[i - 2], 17u) ^ rotr32(m[i - 2], 19u) ^ (m[i - 2] >> 10);
        m[i] = m[i - 16] + s0 + m[i - 7] + s1;
    }
    uint32_t a = ctx->state[0], b = ctx->state[1], c = ctx->state[2], d = ctx->state[3];
    uint32_t e = ctx->state[4], f = ctx->state[5], g = ctx->state[6], h = ctx->state[7];
    for (int i = 0; i < 64; ++i) {
        uint32_t s1 = rotr32(e, 6u) ^ rotr32(e, 11u) ^ rotr32(e, 25u);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = h + s1 + ch + k[i] + m[i];
        uint32_t s0 = rotr32(a, 2u) ^ rotr32(a, 13u) ^ rotr32(a, 22u);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = s0 + maj;
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    ctx->state[0] += a; ctx->state[1] += b; ctx->state[2] += c; ctx->state[3] += d;
    ctx->state[4] += e; ctx->state[5] += f; ctx->state[6] += g; ctx->state[7] += h;
}

static void sha256_init(aim_qe_sha256_ctx *ctx)
{
    ctx->datalen = 0;
    ctx->bitlen = 0;
    ctx->state[0] = 0x6a09e667u; ctx->state[1] = 0xbb67ae85u;
    ctx->state[2] = 0x3c6ef372u; ctx->state[3] = 0xa54ff53au;
    ctx->state[4] = 0x510e527fu; ctx->state[5] = 0x9b05688cu;
    ctx->state[6] = 0x1f83d9abu; ctx->state[7] = 0x5be0cd19u;
}

static void sha256_update(aim_qe_sha256_ctx *ctx, const uint8_t *data, size_t len)
{
    for (size_t i = 0; i < len; ++i) {
        ctx->data[ctx->datalen++] = data[i];
        if (ctx->datalen == 64u) {
            sha256_transform(ctx, ctx->data);
            ctx->bitlen += 512u;
            ctx->datalen = 0;
        }
    }
}

static void sha256_final(aim_qe_sha256_ctx *ctx, uint8_t hash[32])
{
    size_t i = ctx->datalen;
    if (ctx->datalen < 56u) {
        ctx->data[i++] = 0x80u;
        while (i < 56u) ctx->data[i++] = 0x00u;
    } else {
        ctx->data[i++] = 0x80u;
        while (i < 64u) ctx->data[i++] = 0x00u;
        sha256_transform(ctx, ctx->data);
        memset(ctx->data, 0, 56u);
    }
    ctx->bitlen += (uint64_t)ctx->datalen * 8u;
    for (int j = 0; j < 8; ++j) {
        ctx->data[63 - j] = (uint8_t)((ctx->bitlen >> (8 * j)) & 0xffu);
    }
    sha256_transform(ctx, ctx->data);
    for (int j = 0; j < 8; ++j) {
        hash[j * 4 + 0] = (uint8_t)((ctx->state[j] >> 24) & 0xffu);
        hash[j * 4 + 1] = (uint8_t)((ctx->state[j] >> 16) & 0xffu);
        hash[j * 4 + 2] = (uint8_t)((ctx->state[j] >> 8) & 0xffu);
        hash[j * 4 + 3] = (uint8_t)(ctx->state[j] & 0xffu);
    }
}

int32_t aim_qe_sha256_file(const char *path, char hex_out[65])
{
    if (!hex_out) return -1;
    memset(hex_out, 0, 65u);
    if (!path || !*path) {
        snprintf(hex_out, 65u, "unavailable");
        return -1;
    }
    FILE *fp = fopen(path, "rb");
    if (!fp) {
        snprintf(hex_out, 65u, "unavailable");
        return -4;
    }
    aim_qe_sha256_ctx ctx;
    sha256_init(&ctx);
    uint8_t buf[16384];
    size_t nr = 0;
    while ((nr = fread(buf, 1u, sizeof(buf), fp)) > 0u) {
        sha256_update(&ctx, buf, nr);
    }
    int ferr = ferror(fp);
    fclose(fp);
    if (ferr) {
        snprintf(hex_out, 65u, "unavailable");
        return -4;
    }
    uint8_t digest[32];
    sha256_final(&ctx, digest);
    static const char hex[] = "0123456789abcdef";
    for (size_t i = 0; i < 32u; ++i) {
        hex_out[2u * i + 0u] = hex[(digest[i] >> 4) & 0x0fu];
        hex_out[2u * i + 1u] = hex[digest[i] & 0x0fu];
    }
    hex_out[64] = '\0';
    return 0;
}

#ifdef __AIM_H5

/* -------------------------------------------------------------------------
 * HDF5 Helper Primitives (libver V110 + creation-order tracking)
 * ------------------------------------------------------------------------- */
static hid_t make_fapl(void)
{
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    if (fapl < 0) return -1;
    (void)H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG);
#ifdef H5F_LIBVER_V110
    if (H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110) < 0) {
        H5Pclose(fapl);
        return -1;
    }
#else
    if (H5Pset_libver_bounds(fapl, H5F_LIBVER_LATEST, H5F_LIBVER_LATEST) < 0) {
        H5Pclose(fapl);
        return -1;
    }
#endif
    return fapl;
}

static hid_t make_fcpl(void)
{
    hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
    if (fcpl < 0) return -1;
    (void)H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return fcpl;
}

static hid_t make_gcpl(void)
{
    hid_t gcpl = H5Pcreate(H5P_GROUP_CREATE);
    if (gcpl < 0) return -1;
    (void)H5Pset_link_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return gcpl;
}

static hid_t ensure_group(hid_t loc, const char *name)
{
    htri_t ex = H5Lexists(loc, name, H5P_DEFAULT);
    if (ex > 0) return H5Gopen2(loc, name, H5P_DEFAULT);
    hid_t gcpl = make_gcpl();
    hid_t g = (gcpl >= 0) ? H5Gcreate2(loc, name, H5P_DEFAULT, gcpl, H5P_DEFAULT) : -1;
    if (gcpl >= 0) H5Pclose(gcpl);
    return g;
}

static void delete_if_exists(hid_t loc, const char *name)
{
    htri_t ex = H5Lexists(loc, name, H5P_DEFAULT);
    if (ex > 0) (void)H5Ldelete(loc, name, H5P_DEFAULT);
}

static int put_str_attr(hid_t loc, const char *name, const char *val)
{
    htri_t ex = H5Aexists(loc, name);
    if (ex > 0) (void)H5Adelete(loc, name);
    const char *s = val ? val : "";
    size_t len = strlen(s);
    if (len == 0u) len = 1u;
    hid_t tid = H5Tcopy(H5T_C_S1);
    if (tid < 0) return 0;
    H5Tset_size(tid, len);
    H5Tset_strpad(tid, H5T_STR_NULLTERM);
    H5Tset_cset(tid, H5T_CSET_UTF8);
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t aid = (sid >= 0) ? H5Acreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (aid >= 0 && H5Awrite(aid, tid, s) >= 0);
    if (aid >= 0) H5Aclose(aid);
    if (sid >= 0) H5Sclose(sid);
    H5Tclose(tid);
    return ok;
}

static int put_i32_attr(hid_t loc, const char *name, int32_t val)
{
    htri_t ex = H5Aexists(loc, name);
    if (ex > 0) (void)H5Adelete(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t aid = (sid >= 0) ? H5Acreate2(loc, name, H5T_NATIVE_INT32, sid, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (aid >= 0 && H5Awrite(aid, H5T_NATIVE_INT32, &val) >= 0);
    if (aid >= 0) H5Aclose(aid);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_str_scalar(hid_t loc, const char *name, const char *val)
{
    delete_if_exists(loc, name);
    const char *s = val ? val : "";
    size_t len = strlen(s);
    if (len == 0u) len = 1u;
    hid_t tid = H5Tcopy(H5T_C_S1);
    if (tid < 0) return 0;
    H5Tset_size(tid, len);
    H5Tset_strpad(tid, H5T_STR_NULLTERM);
    H5Tset_cset(tid, H5T_CSET_UTF8);
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t did = (sid >= 0) ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (did >= 0 && H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, s) >= 0);
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    H5Tclose(tid);
    return ok;
}

static int put_i32_scalar(hid_t loc, const char *name, int32_t val)
{
    delete_if_exists(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t did = (sid >= 0) ? H5Dcreate2(loc, name, H5T_NATIVE_INT32, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (did >= 0 && H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) >= 0);
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_f64_scalar(hid_t loc, const char *name, double val)
{
    delete_if_exists(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t did = (sid >= 0) ? H5Dcreate2(loc, name, H5T_NATIVE_DOUBLE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (did >= 0 && H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) >= 0);
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_i32_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf)
{
    delete_if_exists(loc, name);
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    hid_t did = (sid >= 0) ? H5Dcreate2(loc, name, H5T_NATIVE_INT32, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (did >= 0 && H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0);
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_f64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf)
{
    delete_if_exists(loc, name);
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    hid_t did = (sid >= 0) ? H5Dcreate2(loc, name, H5T_NATIVE_DOUBLE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (did >= 0 && H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0);
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_u8_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const uint8_t *buf)
{
    delete_if_exists(loc, name);
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    hid_t did = (sid >= 0) ? H5Dcreate2(loc, name, H5T_NATIVE_UINT8, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (did >= 0 && H5Dwrite(did, H5T_NATIVE_UINT8, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0);
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_str_arr(hid_t loc, const char *name, size_t n, size_t stride, const char *fixed_buf)
{
    delete_if_exists(loc, name);
    if (n == 0u || stride == 0u || !fixed_buf) return 1;
    hid_t tid = H5Tcopy(H5T_C_S1);
    if (tid < 0) return 0;
    H5Tset_size(tid, stride);
    H5Tset_strpad(tid, H5T_STR_NULLTERM);
    H5Tset_cset(tid, H5T_CSET_UTF8);
    hsize_t d[1] = {(hsize_t)n};
    hid_t sid = H5Screate_simple(1, d, NULL);
    hid_t did = (sid >= 0) ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = (did >= 0 && H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, fixed_buf) >= 0);
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    H5Tclose(tid);
    return ok;
}

static void trim_copy(const char *src, size_t max_len, char *dst, size_t dst_cap)
{
    if (!dst || dst_cap == 0u) return;
    if (!src) { dst[0] = '\0'; return; }
    size_t n = max_len;
    while (n > 0u && (src[n - 1u] == ' ' || src[n - 1u] == '\0')) --n;
    size_t s = 0u;
    while (s < n && src[s] == ' ') ++s;
    size_t len = (n > s) ? (n - s) : 0u;
    if (len >= dst_cap) len = dst_cap - 1u;
    if (len > 0u) memcpy(dst, src + s, len);
    dst[len] = '\0';
}

int32_t aim_qe_h5_write_periodic(const aim_qe_h5_desc *desc)
{
    if (!desc || !desc->h5_path || !*desc->h5_path || desc->n_atoms < 1 ||
        !desc->atomic_numbers || !desc->nuclear_charges || !desc->coordinates_bohr ||
        !desc->lattice_bohr || !desc->reciprocal_inv_bohr ||
        desc->nr1 < 1 || desc->nr2 < 1 || desc->nr3 < 1 ||
        desc->nr1x < desc->nr1 || desc->nr2x < desc->nr2 || desc->nr3x < desc->nr3 ||
        !desc->density_grid) {
        return -1;
    }

    const size_t nr1x = (size_t)desc->nr1x;
    const size_t nr2x = (size_t)desc->nr2x;
    const size_t nr3x = (size_t)desc->nr3x;
    if (nr1x > SIZE_MAX / nr2x || nr1x * nr2x > SIZE_MAX / nr3x ||
        nr1x * nr2x * nr3x > SIZE_MAX / sizeof(double)) {
        return -1;
    }

    aim_qe_h5_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    H5Eget_auto2(H5E_DEFAULT, &old_func, &old_client);
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);

    hid_t fid = -1;
    FILE *probe = fopen(desc->h5_path, "rb");
    if (probe) {
        fclose(probe);
        hid_t fapl = make_fapl();
        fid = (fapl >= 0) ? H5Fopen(desc->h5_path, H5F_ACC_RDWR, fapl) : -1;
        if (fapl >= 0) H5Pclose(fapl);
    }
    if (fid < 0) {
        hid_t fcpl = make_fcpl();
        hid_t fapl = make_fapl();
        fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(desc->h5_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
        if (fcpl >= 0) H5Pclose(fcpl);
        if (fapl >= 0) H5Pclose(fapl);
    }
    if (fid < 0) {
        H5Eset_auto2(H5E_DEFAULT, old_func, old_client);
        aim_qe_h5_unlock();
        return -4;
    }

    int ok = put_i32_attr(fid, "index_base", 0) &&
             put_str_attr(fid, "format", "aimh5") &&
             put_str_attr(fid, "format_name", "AIM HDF5") &&
             put_str_attr(fid, "format_version", "1.0.0") &&
             put_str_attr(fid, "units", "hartree_atomic_units") &&
             put_str_attr(fid, "source_format", "QE-PW-PAW") &&
             put_str_attr(fid, "producer", "quantum-espresso") &&
             put_str_attr(fid, "hdf5_libver", "v110") &&
             put_str_attr(fid, "title", desc->title ? desc->title : "");

    /* Exact 14-group aimh5 1.0.0 hierarchy */
    hid_t g_geom   = ok ? ensure_group(fid, "geometry") : -1;
    hid_t g_sys    = ok ? ensure_group(fid, "system") : -1;
    hid_t g_bas    = ok ? ensure_group(fid, "basis") : -1;
    hid_t g_orb    = ok ? ensure_group(fid, "orbitals") : -1;
    hid_t g_rdm    = ok ? ensure_group(fid, "rdm") : -1;
    hid_t g_fld    = ok ? ensure_group(fid, "fields") : -1;
    hid_t g_mc     = ok ? ensure_group(fid, "multicomponent") : -1;
    hid_t g_int    = ok ? ensure_group(fid, "integrals") : -1;
    hid_t g_approx = ok ? ensure_group(fid, "approx_density") : -1;
    hid_t g_aim    = ok ? ensure_group(fid, "aim") : -1;
    hid_t g_meta   = ok ? ensure_group(fid, "metadata") : -1;
    hid_t g_traj   = ok ? ensure_group(fid, "trajectory") : -1;
    hid_t g_resp   = ok ? ensure_group(fid, "response") : -1;
    hid_t g_pass   = ok ? ensure_group(fid, "wfx_passthrough") : -1;
    hid_t g_per    = ok ? ensure_group(fid, "periodic") : -1;
    if (g_geom < 0 || g_sys < 0 || g_bas < 0 || g_orb < 0 || g_rdm < 0 || g_fld < 0 ||
        g_mc < 0 || g_int < 0 || g_approx < 0 || g_aim < 0 || g_meta < 0 ||
        g_traj < 0 || g_resp < 0 || g_pass < 0 || g_per < 0) {
        ok = 0;
    }

    if (ok) {
        hsize_t da[1] = {(hsize_t)desc->n_atoms};
        hsize_t dc[2] = {(hsize_t)desc->n_atoms, 3u};
        hsize_t d33[2] = {3u, 3u};
        ok = put_i32_scalar(g_geom, "n_atoms", desc->n_atoms) &&
             put_f64_arr(g_geom, "atomic_numbers", 1, da, desc->atomic_numbers) &&
             put_f64_arr(g_geom, "nuclear_charges", 1, da, desc->nuclear_charges) &&
             put_f64_arr(g_geom, "coordinates_bohr", 2, dc, desc->coordinates_bohr) &&
             put_f64_arr(g_geom, "lattice_vectors_bohr", 2, d33, desc->lattice_bohr) &&
             put_f64_arr(g_geom, "reciprocal_vectors_inv_bohr", 2, d33, desc->reciprocal_inv_bohr) &&
             put_f64_scalar(g_geom, "cell_volume_bohr3", desc->cell_volume_bohr3) &&
             put_i32_scalar(g_geom, "is_periodic", 1);
    }

    if (ok) {
        ok = put_str_scalar(g_sys, "title", desc->title ? desc->title : "") &&
             put_str_scalar(g_sys, "keywords", desc->keywords ? desc->keywords : "PLANE_WAVE PERIODIC") &&
             put_str_scalar(g_sys, "model", desc->model ? desc->model : "KS-DFT") &&
             put_f64_scalar(g_sys, "net_charge", desc->net_charge) &&
             put_f64_scalar(g_sys, "n_electrons", desc->n_electrons) &&
             put_f64_scalar(g_sys, "energy_hartree", desc->energy_hartree) &&
             put_f64_scalar(g_sys, "fermi_energy_hartree", desc->fermi_energy_hartree) &&
             put_f64_scalar(g_sys, "ecutwfc_hartree", desc->ecutwfc_hartree) &&
             put_f64_scalar(g_sys, "ecutrho_hartree", desc->ecutrho_hartree) &&
             put_i32_scalar(g_sys, "n_kpoints", desc->n_kpoints) &&
             put_i32_scalar(g_sys, "n_bands", desc->n_bands) &&
             put_i32_scalar(g_sys, "n_spin", desc->n_spin) &&
             put_i32_scalar(g_sys, "is_four_component", 0) &&
             put_i32_scalar(g_sys, "is_spinor", desc->is_spinor ? 1 : 0) &&
             put_i32_scalar(g_sys, "is_spin_free", desc->is_spinor ? 0 : 1) &&
             put_i32_scalar(g_sys, "pair_density_unavailable", 1) &&
             put_i32_scalar(g_sys, "no_exchange", 0) &&
             put_i32_scalar(g_sys, "xc_tier", 3);
    }

    if (ok) {
        ok = put_str_scalar(g_bas, "basis_kind", desc->is_paw ? "plane_wave_paw" : "plane_wave") &&
             put_f64_scalar(g_bas, "ecutwfc_hartree", desc->ecutwfc_hartree) &&
             put_f64_scalar(g_bas, "ecutrho_hartree", desc->ecutrho_hartree);
        if (ok && desc->n_kpoints > 0 && desc->kpoints_cart_inv_bohr && desc->kpoint_weights) {
            hsize_t dk3[2] = {(hsize_t)desc->n_kpoints, 3u};
            hsize_t dk1[1] = {(hsize_t)desc->n_kpoints};
            ok = put_f64_arr(g_bas, "kpoints_cart_inv_bohr", 2, dk3, desc->kpoints_cart_inv_bohr) &&
                 put_f64_arr(g_bas, "kpoint_weights", 1, dk1, desc->kpoint_weights);
        }
        if (ok && desc->n_species > 0 && desc->species) {
            size_t ns = (size_t)desc->n_species;
            char *syms = (char *)calloc(ns * 16u, 1u);
            char *names = (char *)calloc(ns * 256u, 1u);
            char *hashes = (char *)calloc(ns * 65u, 1u);
            double *zv = (double *)calloc(ns, sizeof(double));
            double *qc = (double *)calloc(ns, sizeof(double));
            int32_t *ipaw = (int32_t *)calloc(ns, sizeof(int32_t));
            if (!syms || !names || !hashes || !zv || !qc || !ipaw) {
                ok = 0;
            } else {
                for (size_t s = 0u; s < ns; ++s) {
                    snprintf(syms + s * 16u, 16u, "%s", desc->species[s].symbol ? desc->species[s].symbol : "");
                    snprintf(names + s * 256u, 256u, "%s", desc->species[s].upf_name ? desc->species[s].upf_name : "");
                    char h65[65];
                    (void)aim_qe_sha256_file(desc->species[s].upf_path, h65);
                    snprintf(hashes + s * 65u, 65u, "%s", h65);
                    zv[s] = desc->species[s].valence_charge;
                    qc[s] = desc->species[s].core_electrons;
                    ipaw[s] = desc->species[s].is_paw ? 1 : 0;
                }
                hid_t g_upf = ensure_group(g_bas, "upf_species");
                if (g_upf < 0) {
                    ok = 0;
                } else {
                    hsize_t ds1[1] = {(hsize_t)ns};
                    ok = put_i32_scalar(g_upf, "n_species", desc->n_species) &&
                         put_str_arr(g_upf, "species_symbols", ns, 16u, syms) &&
                         put_str_arr(g_upf, "upf_filenames", ns, 256u, names) &&
                         put_str_arr(g_upf, "upf_sha256", ns, 65u, hashes) &&
                         put_f64_arr(g_upf, "valence_charges", 1, ds1, zv) &&
                         put_f64_arr(g_upf, "core_electrons", 1, ds1, qc) &&
                         put_i32_arr(g_upf, "is_paw", 1, ds1, ipaw);
                    H5Gclose(g_upf);
                }
                if (ok) {
                    ok = put_str_arr(g_meta, "upf_filenames", ns, 256u, names) &&
                         put_str_arr(g_meta, "upf_sha256", ns, 65u, hashes);
                }
            }
            free(syms); free(names); free(hashes); free(zv); free(qc); free(ipaw);
        }
    }

    if (ok) {
        ok = put_i32_scalar(g_orb, "n_kpoints", desc->n_kpoints) &&
             put_i32_scalar(g_orb, "n_bands", desc->n_bands);
        if (ok && desc->n_kpoints > 0 && desc->kpoint_weights) {
            hsize_t dk1[1] = {(hsize_t)desc->n_kpoints};
            ok = put_f64_arr(g_orb, "kpoint_weights", 1, dk1, desc->kpoint_weights);
        }
        if (ok && desc->n_kpoints > 0 && desc->n_bands > 0 &&
            desc->occupations && desc->energies_hartree) {
            hsize_t dkb[2] = {(hsize_t)desc->n_kpoints, (hsize_t)desc->n_bands};
            ok = put_f64_arr(g_orb, "occupations", 2, dkb, desc->occupations) &&
                 put_f64_arr(g_orb, "energies_hartree", 2, dkb, desc->energies_hartree);
        }
    }

    if (ok) {
        ok = put_i32_scalar(g_rdm, "rdm_available", 0);
    }

    if (ok) {
        const char *fkind = desc->field_kind ? desc->field_kind : "pseudo";
        int32_t dims3[3] = {desc->nr1, desc->nr2, desc->nr3};
        hsize_t d_dims3[1] = {3u};
        hsize_t d_grid[3] = {(hsize_t)desc->nr3, (hsize_t)desc->nr2, (hsize_t)desc->nr1};
        size_t n_dense = (size_t)desc->nr1 * (size_t)desc->nr2 * (size_t)desc->nr3;
        double *dense = (double *)malloc(n_dense * sizeof(double));
        if (!dense) {
            ok = 0;
        } else {
            size_t stride_k = (size_t)desc->nr1x * (size_t)desc->nr2x;
            for (int32_t k = 0; k < desc->nr3; ++k) {
                for (int32_t j = 0; j < desc->nr2; ++j) {
                    const double *src = desc->density_grid +
                                        (size_t)k * stride_k + (size_t)j * (size_t)desc->nr1x;
                    double *dst = dense + ((size_t)k * (size_t)desc->nr2 + (size_t)j) * (size_t)desc->nr1;
                    memcpy(dst, src, (size_t)desc->nr1 * sizeof(double));
                }
            }
            ok = put_str_scalar(g_fld, "field_kind", fkind) &&
                 put_i32_scalar(g_fld, "plot_num", desc->plot_num) &&
                 put_i32_arr(g_fld, "fft_dims", 1, d_dims3, dims3) &&
                 put_f64_scalar(g_fld, "integrated_electrons", desc->integrated_electrons) &&
                 put_str_scalar(g_fld, "grid_order", "c_nz_ny_nx_from_fortran_nr1_nr2_nr3") &&
                 put_f64_arr(g_fld, "density_grid", 3, d_grid, dense) &&
                 put_f64_arr(g_fld, fkind, 3, d_grid, dense);
            free(dense);
        }
    }

    /* Canonical periodic-grid interface. The native QE allocation is
     * Fortran field(nr1x,nr2x,nr3x), whose contiguous order is z,y,x. AIM
     * stores its periodic grid as C [nx][ny][nz], so transpose explicitly;
     * keep the native /fields dataset and its order above as source evidence. */
    if (ok) {
        const size_t nx = (size_t)desc->nr1;
        const size_t ny = (size_t)desc->nr2;
        const size_t nz = (size_t)desc->nr3;
        const size_t n_grid = nx * ny * nz;
        double *rho_periodic = (double *)malloc(n_grid * sizeof(double));
        if (!rho_periodic) {
            ok = 0;
        } else {
            const size_t native_y = nr1x;
            const size_t native_z = native_y * nr2x;
            for (size_t i = 0u; i < nx; ++i) {
                for (size_t j = 0u; j < ny; ++j) {
                    for (size_t k = 0u; k < nz; ++k) {
                        const size_t src = k * native_z + j * native_y + i;
                        const size_t dst = (i * ny + j) * nz + k;
                        rho_periodic[dst] = desc->density_grid[src];
                    }
                }
            }
            const int32_t mesh[3] = {desc->nr1, desc->nr2, desc->nr3};
            const hsize_t d3[1] = {3u};
            const hsize_t d33_periodic[2] = {3u, 3u};
            const hsize_t d_rho[3] = {(hsize_t)desc->nr1,
                                       (hsize_t)desc->nr2,
                                       (hsize_t)desc->nr3};
            ok = put_str_scalar(g_per, "source_schema", "qe_pw_native_fft_grid") &&
                 put_f64_arr(g_per, "lattice_vectors_bohr", 2, d33_periodic, desc->lattice_bohr) &&
                 put_i32_arr(g_per, "mesh", 1, d3, mesh) &&
                 put_f64_scalar(g_per, "nelec", desc->n_electrons) &&
                 put_i32_scalar(g_per, "nelec_source_reported", 1) &&
                 put_f64_arr(g_per, "rho_grid", 3, d_rho, rho_periodic);
            free(rho_periodic);
        }
    }

    if (ok) {
        ok = put_i32_scalar(g_int, "has_integrals", 0) &&
             put_i32_attr(g_approx, "present", 0) &&
             put_str_scalar(g_aim, "status", "pending") &&
             put_i32_scalar(g_aim, "has_topology", 0) &&
             put_i32_scalar(g_aim, "has_basins", 0) &&
             put_i32_scalar(g_aim, "has_iqa", 0) &&
             put_str_scalar(g_meta, "producer", "quantum-espresso") &&
             put_str_scalar(g_meta, "format_version", "1.0.0") &&
             put_str_scalar(g_meta, "molecule_title", desc->title ? desc->title : "") &&
             put_str_scalar(g_meta, "kpoint_weight_convention",
                            "QE raw wk; includes degspin=2 for n_spin=1") &&
             put_str_scalar(g_meta, "orbital_occupation_convention",
                            "QE raw wg; already includes wk weighting") &&
             put_i32_scalar(g_meta, "paw_core_restoration", desc->is_paw ? 1 : 0);
    }

    if (ok && desc->wfx_path_opt && *desc->wfx_path_opt) {
        FILE *wf = fopen(desc->wfx_path_opt, "rb");
        if (wf) {
            if (fseek(wf, 0, SEEK_END) == 0) {
                long sz = ftell(wf);
                if (sz > 0 && fseek(wf, 0, SEEK_SET) == 0) {
                    uint8_t *wbuf = (uint8_t *)malloc((size_t)sz);
                    if (wbuf && fread(wbuf, 1u, (size_t)sz, wf) == (size_t)sz) {
                        hsize_t dw[1] = {(hsize_t)sz};
                        ok = put_u8_arr(g_pass, "raw_wfx_text", 1, dw, wbuf);
                    }
                    free(wbuf);
                }
            }
            fclose(wf);
        }
    }

    if (g_pass   >= 0) H5Gclose(g_pass);
    if (g_per    >= 0) H5Gclose(g_per);
    if (g_resp   >= 0) H5Gclose(g_resp);
    if (g_traj   >= 0) H5Gclose(g_traj);
    if (g_meta   >= 0) H5Gclose(g_meta);
    if (g_aim    >= 0) H5Gclose(g_aim);
    if (g_approx >= 0) H5Gclose(g_approx);
    if (g_int    >= 0) H5Gclose(g_int);
    if (g_mc     >= 0) H5Gclose(g_mc);
    if (g_fld    >= 0) H5Gclose(g_fld);
    if (g_rdm    >= 0) H5Gclose(g_rdm);
    if (g_orb    >= 0) H5Gclose(g_orb);
    if (g_bas    >= 0) H5Gclose(g_bas);
    if (g_sys    >= 0) H5Gclose(g_sys);
    if (g_geom   >= 0) H5Gclose(g_geom);
    H5Fclose(fid);

    H5Eset_auto2(H5E_DEFAULT, old_func, old_client);
    aim_qe_h5_unlock();
    return ok ? 0 : -4;
}

#else /* !__AIM_H5 */

static void trim_copy(const char *src, size_t max_len, char *dst, size_t dst_cap)
{
    (void)src; (void)max_len;
    if (dst && dst_cap > 0u) dst[0] = '\0';
}

int32_t aim_qe_h5_write_periodic(const aim_qe_h5_desc *desc)
{
    (void)desc;
    return -8;
}

#endif /* __AIM_H5 */

int32_t aim_qe_h5_export_c(
    const char *h5_path,
    const char *wfx_path_opt,
    const char *title,
    const char *keywords,
    const char *model,
    const char *field_kind,
    int32_t plot_num,
    int32_t n_atoms,
    const double *atomic_numbers,
    const double *nuclear_charges,
    const double *coordinates_bohr,
    const double *lattice_bohr,
    const double *reciprocal_inv_bohr,
    double cell_volume_bohr3,
    double net_charge,
    double n_electrons,
    double energy_hartree,
    double fermi_energy_hartree,
    double ecutwfc_hartree,
    double ecutrho_hartree,
    int32_t n_spin,
    int32_t is_spinor,
    int32_t is_paw,
    int32_t n_kpoints,
    int32_t n_bands,
    const double *kpoints_cart_inv_bohr,
    const double *kpoint_weights,
    const double *occupations,
    const double *energies_hartree,
    int32_t n_species,
    const char *species_symbols_flat,
    int32_t species_sym_stride,
    const char *upf_paths_flat,
    int32_t upf_path_stride,
    const char *upf_names_flat,
    int32_t upf_name_stride,
    const double *species_zv,
    const double *species_qcore,
    const int32_t *species_is_paw,
    int32_t nr1,
    int32_t nr2,
    int32_t nr3,
    int32_t nr1x,
    int32_t nr2x,
    int32_t nr3x,
    double integrated_electrons,
    const double *density_grid)
{
    aim_qe_h5_species *sp = NULL;
    char *sym_buf = NULL;
    char *path_buf = NULL;
    char *name_buf = NULL;
    if (n_species > 0) {
        sp = (aim_qe_h5_species *)calloc((size_t)n_species, sizeof(aim_qe_h5_species));
        sym_buf = (char *)calloc((size_t)n_species * 16u, 1u);
        path_buf = (char *)calloc((size_t)n_species * 512u, 1u);
        name_buf = (char *)calloc((size_t)n_species * 256u, 1u);
        if (!sp || !sym_buf || !path_buf || !name_buf) {
            free(sp); free(sym_buf); free(path_buf); free(name_buf);
            return -2;
        }
        for (int32_t i = 0; i < n_species; ++i) {
            if (species_symbols_flat && species_sym_stride > 0) {
                trim_copy(species_symbols_flat + (size_t)i * (size_t)species_sym_stride,
                          (size_t)species_sym_stride, sym_buf + (size_t)i * 16u, 16u);
            }
            if (upf_paths_flat && upf_path_stride > 0) {
                trim_copy(upf_paths_flat + (size_t)i * (size_t)upf_path_stride,
                          (size_t)upf_path_stride, path_buf + (size_t)i * 512u, 512u);
            }
            if (upf_names_flat && upf_name_stride > 0) {
                trim_copy(upf_names_flat + (size_t)i * (size_t)upf_name_stride,
                          (size_t)upf_name_stride, name_buf + (size_t)i * 256u, 256u);
            }
            sp[i].symbol = sym_buf + (size_t)i * 16u;
            sp[i].upf_path = path_buf + (size_t)i * 512u;
            sp[i].upf_name = name_buf + (size_t)i * 256u;
            sp[i].valence_charge = species_zv ? species_zv[i] : 0.0;
            sp[i].core_electrons = species_qcore ? species_qcore[i] : 0.0;
            sp[i].is_paw = species_is_paw ? species_is_paw[i] : 0;
        }
    }

    aim_qe_h5_desc desc;
    memset(&desc, 0, sizeof(desc));
    desc.h5_path = h5_path;
    desc.wfx_path_opt = wfx_path_opt;
    desc.title = title;
    desc.keywords = keywords;
    desc.model = model;
    desc.field_kind = field_kind;
    desc.plot_num = plot_num;
    desc.n_atoms = n_atoms;
    desc.atomic_numbers = atomic_numbers;
    desc.nuclear_charges = nuclear_charges;
    desc.coordinates_bohr = coordinates_bohr;
    desc.lattice_bohr = lattice_bohr;
    desc.reciprocal_inv_bohr = reciprocal_inv_bohr;
    desc.cell_volume_bohr3 = cell_volume_bohr3;
    desc.net_charge = net_charge;
    desc.n_electrons = n_electrons;
    desc.energy_hartree = energy_hartree;
    desc.fermi_energy_hartree = fermi_energy_hartree;
    desc.ecutwfc_hartree = ecutwfc_hartree;
    desc.ecutrho_hartree = ecutrho_hartree;
    desc.n_spin = n_spin;
    desc.is_spinor = is_spinor;
    desc.is_paw = is_paw;
    desc.n_kpoints = n_kpoints;
    desc.n_bands = n_bands;
    desc.kpoints_cart_inv_bohr = kpoints_cart_inv_bohr;
    desc.kpoint_weights = kpoint_weights;
    desc.occupations = occupations;
    desc.energies_hartree = energies_hartree;
    desc.n_species = n_species;
    desc.species = sp;
    desc.nr1 = nr1;
    desc.nr2 = nr2;
    desc.nr3 = nr3;
    desc.nr1x = nr1x;
    desc.nr2x = nr2x;
    desc.nr3x = nr3x;
    desc.integrated_electrons = integrated_electrons;
    desc.density_grid = density_grid;

    int32_t rc = aim_qe_h5_write_periodic(&desc);
    free(sp);
    free(sym_buf);
    free(path_buf);
    free(name_buf);
    return rc;
}
