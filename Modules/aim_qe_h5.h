/*
 * aim_qe_h5.h — Canonical AIM HDF5 and periodic-grid exporter for Quantum ESPRESSO
 *
 * Copyright (C) 2026 Eric Brown; AIM periodic-grid interface updated 2026-12-16.
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_QE_H5_H
#define AIM_QE_H5_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct aim_qe_h5_species {
    const char *symbol;
    const char *upf_path;
    const char *upf_name;
    double valence_charge;
    double core_electrons;
    int32_t is_paw;
} aim_qe_h5_species;

typedef struct aim_qe_h5_desc {
    const char *h5_path;
    const char *wfx_path_opt;
    const char *title;
    const char *keywords;
    const char *model;
    const char *field_kind;     /* "pseudo", "paw_ae_valence", "paw_ae_total" */
    int32_t plot_num;           /* 0, 17, or 21 */
    int32_t n_atoms;
    const double *atomic_numbers;       /* [n_atoms] */
    const double *nuclear_charges;      /* [n_atoms] */
    const double *coordinates_bohr;     /* [n_atoms * 3] */
    const double *lattice_bohr;         /* [3 * 3] row-major [a1; a2; a3] */
    const double *reciprocal_inv_bohr;  /* [3 * 3] row-major [b1; b2; b3] */
    double cell_volume_bohr3;
    double net_charge;
    double n_electrons;
    double energy_hartree;
    double fermi_energy_hartree;
    double ecutwfc_hartree;
    double ecutrho_hartree;
    int32_t n_spin;
    int32_t is_spinor;
    int32_t is_paw;
    int32_t n_kpoints;
    int32_t n_bands;
    const double *kpoints_cart_inv_bohr; /* [n_kpoints * 3] */
    const double *kpoint_weights;        /* [n_kpoints] */
    const double *occupations;           /* [n_kpoints * n_bands] */
    const double *energies_hartree;      /* [n_kpoints * n_bands] */
    int32_t n_species;
    const aim_qe_h5_species *species;    /* [n_species] */
    int32_t nr1;
    int32_t nr2;
    int32_t nr3;
    int32_t nr1x;
    int32_t nr2x;
    int32_t nr3x;
    double integrated_electrons;
    const double *density_grid;          /* Fortran layout field(nr1x, nr2x, nr3x) */
} aim_qe_h5_desc;

/* Process-wide recursive mutex serializing HDF5 I/O */
void aim_qe_h5_lock(void);
void aim_qe_h5_unlock(void);

/* Compute lowercase hex SHA-256 of a file (65-byte buffer including NUL). Returns 0 on success. */
int32_t aim_qe_sha256_file(const char *path, char hex_out[65]);

/* Write or update a canonical aimh5 1.0.0 (libver V110) periodic plane-wave/PAW file.
 * Returns 0 on success, negative on error. */
int32_t aim_qe_h5_write_periodic(const aim_qe_h5_desc *desc);

/* Fortran C-interop entry point (all arrays flattened, fixed-width strings). */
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
    const double *density_grid);

#ifdef __cplusplus
}
#endif

#endif /* AIM_QE_H5_H */
