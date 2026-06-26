/**
 * @file pe_signal.c
 * @brief PE Signal Generation — Design of Persistently Exciting Inputs
 *
 * Knowledge Level: L5 — Algorithms/Methods
 *
 * Implements five distinct signal types with guaranteed PE properties:
 * 1. Sum-of-sinusoids — PE order 2n via distinct frequencies
 * 2. PRBS (Pseudo-Random Binary Sequence) — Broadband excitation
 * 3. Chirp (frequency sweep) — Controlled frequency range
 * 4. Multisine with Schroeder phases — Minimum crest factor
 * 5. Band-limited white noise — Infinite excitation order
 *
 * Reference: Pintelon & Schoukens (2012), Godfrey (1993),
 *            Schroeder (1970), Boyd & Sastry (1986)
 */

#include "pe_signal.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define PE_PI 3.14159265358979323846
#define PE_EPS 1e-14

/* ================================================================
 * pe_signal_sinusoidal_sum
 *
 * Generates: u(t) = sum_{i=0}^{n-1} A_i * sin(omega_i * t + phi_i)
 *
 * Theorem (Boyd & Sastry, 1986):
 *   A sum of m sinusoids with distinct non-zero frequencies and
 *   non-zero amplitudes provides PE of order 2m (continuous-time)
 *   or 2m+1 (discrete-time).
 *
 * Frequencies must satisfy omega_i != omega_j for i != j.
 * Each amplitude A_i must be > 0.
 * ================================================================ */
double pe_signal_sinusoidal_sum(const pe_signal_spec_t *spec, double t)
{
    if (!spec || spec->num_components <= 0) return 0.0;
    double u = 0.0;
    for (int i = 0; i < spec->num_components; i++) {
        double omega = spec->frequencies ? spec->frequencies[i] : 1.0;
        double phi = spec->phases ? spec->phases[i] : 0.0;
        double amp = spec->amplitudes ? spec->amplitudes[i] : 1.0;
        u += amp * sin(omega * t + phi);
    }
    return spec->amplitude * u;
}

/* ================================================================
 * pe_signal_prbs_generate
 *
 * Pseudo-Random Binary Sequence using Linear Feedback Shift Register.
 * The feedback polynomial is primitive of degree n, giving sequence
 * of period N = 2^n - 1. Uses x^7 + x^6 + 1 (primitive).
 *
 * PE property: PRBS of period N excites N/2 distinct frequencies.
 * A sufficiently long PRBS approximates white noise and provides
 * PE of order up to the system dimension.
 *
 * Implementation: 15-bit LFSR with primitive polynomial x^15+x^14+1.
 * Output: +/- amplitude based on MSB of shift register.
 * ================================================================ */
double pe_signal_prbs_generate(const pe_signal_spec_t *spec, int sample_idx)
{
    if (!spec) return 0.0;

    /* 15-bit LFSR with primitive polynomial x^15 + x^14 + 1
     * Feedback taps: bit 15 (MSB) XOR bit 14 -> new LSB */
    static unsigned short lfsr = 0xACE1u;  /* non-zero seed */
    static int initialized = 0;

    if (!initialized || sample_idx == 0) {
        lfsr = 0xACE1u;
        initialized = 1;
    }

    /* Generate sample_idx steps (for random access) */
    for (int i = 0; i <= sample_idx; i++) {
        unsigned short bit = ((lfsr >> 14) ^ (lfsr >> 13)) & 1;
        lfsr = (unsigned short)((lfsr << 1) | bit);
    }

    /* Output +/- amplitude based on MSB */
    double val = (lfsr & 0x4000) ? spec->amplitude : -spec->amplitude;
    return val;
}

/* ================================================================
 * pe_signal_chirp_generate
 *
 * Linear frequency sweep (chirp):
 *   u(t) = A * sin(2*pi * (f0*t + (f1-f0)/(2*T_pre)*t^2))
 *
 * The instantaneous frequency evolves as: f(t) = f0 + (f1-f0)*t/T
 * from f_min to f_max over sweep duration T.
 *
 * PE property: a chirp from f_min to f_max provides excitation
 * at all frequencies in [f_min, f_max]. The effective PE order
 * depends on sweep rate and observation window.
 *
 * Reference: Klauder et al. (1960), The theory and design of chirp radars
 * ================================================================ */
double pe_signal_chirp_generate(const pe_signal_spec_t *spec,
                                 double t, double sweep_T)
{
    if (!spec || sweep_T <= PE_EPS) return 0.0;

    double f0 = spec->freq_min;
    double f1 = spec->freq_max;
    double sweep_rate = (f1 - f0) / (2.0 * sweep_T);

    /* Wrap time modulo sweep period for repetitive sweeps */
    double t_mod = fmod(t, sweep_T);
    double phase = 2.0 * PE_PI * (f0 * t_mod + sweep_rate * t_mod * t_mod);

    return spec->amplitude * sin(phase);
}

/* ================================================================
 * pe_signal_multisine_generate
 *
 * Multisine with Schroeder phase optimization:
 *   u(t) = sum_{k=1}^{N} A_k * sin(2*pi*f_k*t + phi_k)
 *
 * Schroeder phases: phi_k = -pi * k * (k-1) / N
 *
 * This phase choice minimizes the crest factor (peak/RMS ratio),
 * allowing maximum excitation power within amplitude constraints.
 * Theory: The Schroeder phases make the signal approach a
 * frequency-modulated waveform with flat amplitude envelope.
 *
 * PE order: 2*N (continuous) or 2*N+1 (discrete).
 *
 * Reference: Schroeder (1970), Synthesis of low-peak-factor signals
 * ================================================================ */
double pe_signal_multisine_generate(const pe_signal_spec_t *spec, double t)
{
    if (!spec || spec->num_components <= 0) return 0.0;

    int N = spec->num_components;
    double u = 0.0;

    for (int k = 0; k < N; k++) {
        /* Schroeder phase: phi_k = -pi * k * (k+1) / N */
        double phi_k = -PE_PI * (double)(k * (k + 1)) / (double)N;
        double f_k = spec->frequencies ? spec->frequencies[k] : 
            (spec->freq_min + (spec->freq_max - spec->freq_min) * k / (N - 1));
        double amp_k = spec->amplitudes ? spec->amplitudes[k] : (1.0 / sqrt((double)N));

        u += amp_k * sin(2.0 * PE_PI * f_k * t + phi_k);
    }

    return spec->amplitude * u;
}

/* ================================================================
 * pe_signal_white_noise_sample
 *
 * Generates Gaussian white noise via Box-Muller transform:
 *   z = sqrt(-2*ln(U1)) * cos(2*pi*U2)
 * where U1, U2 ~ Uniform(0,1).
 *
 * Uses a 64-bit LCG for uniform random numbers:
 *   X_{n+1} = (a * X_n + c) mod m
 * with a=6364136223846793005, c=1442695040888963407, m=2^64.
 *
 * PE property: white noise has a flat power spectrum, providing
 * theoretical infinite excitation order. In practice, PE of order
 * up to the number of independent samples.
 * ================================================================ */
double pe_signal_white_noise_sample(const pe_signal_spec_t *spec, uint64_t *seed)
{
    if (!spec || !seed) return 0.0;

    /* 64-bit LCG (Knuth, MMIX) */
    *seed = *seed * 6364136223846793005ULL + 1442695040888963407ULL;

    /* Extract two uniform random numbers */
    double u1 = (double)(*seed >> 32) / 4294967296.0;  /* high 32 bits */
    *seed = *seed * 6364136223846793005ULL + 1442695040888963407ULL;
    double u2 = (double)(*seed >> 32) / 4294967296.0;

    /* Box-Muller: generate N(0,1) */
    double r = sqrt(-2.0 * log(u1 + 1e-15));
    double theta = 2.0 * PE_PI * u2;
    double z = r * cos(theta);

    /* Band-limit: scale by amplitude */
    return spec->amplitude * z;
}

/* ================================================================
 * pe_signal_min_sinusoids_for_order
 *
 * Theorem: The minimum number of sinusoids needed for PE of order n:
 *   Continuous-time: m = ceil(n/2)
 *   Discrete-time:   m = ceil((n+1)/2)  (need n+1 freqs for order n)
 *
 * Rationale: Each sinusoid contributes 2 degrees of freedom
 * (amplitude and phase), except DC which contributes 1.
 * Discrete-time has additional constraint from Nyquist frequency.
 * ================================================================ */
int pe_signal_min_sinusoids_for_order(int order, pe_time_domain_t domain)
{
    if (order <= 0) return 0;
    if (domain == PE_TIME_CONTINUOUS)
        return (order + 1) / 2;  /* ceil(n/2) */
    else
        return (order + 2) / 2;  /* ceil((n+1)/2) — Nyquist constraint */
}

/* ================================================================
 * pe_signal_spectral_richness
 *
 * Computes the number of distinct frequency components in a signal
 * by performing DFT and counting peaks above a threshold.
 *
 * Algorithm:
 *   1. Compute DFT magnitude spectrum
 *   2. Find maximum magnitude
 *   3. Count local maxima exceeding threshold_dB below max
 *
 * Spectral richness >= ceil(n/2) implies PE of order >= n.
 * ================================================================ */
int pe_signal_spectral_richness(const double *signal_data, int num_samples,
                                 double sample_rate, double threshold_db)
{
    if (!signal_data || num_samples < 4 || sample_rate <= 0.0) return 0;

    int N = num_samples;
    int Nh = N / 2;
    double *mag = (double *)malloc((size_t)(Nh + 1) * sizeof(double));
    if (!mag) return 0;

    /* DFT */
    for (int k = 0; k <= Nh; k++) {
        double re = 0.0, im = 0.0;
        for (int n = 0; n < N; n++) {
            double angle = 2.0 * PE_PI * k * n / N;
            re += signal_data[n] * cos(angle);
            im -= signal_data[n] * sin(angle);
        }
        mag[k] = sqrt(re * re + im * im) / N;
    }

    /* Maximum magnitude */
    double mmax = 0.0;
    for (int k = 0; k <= Nh; k++)
        if (mag[k] > mmax) mmax = mag[k];

    if (mmax < 1e-15) { free(mag); return 0; }

    /* Threshold: threshold_dB below max => 10^(-dB/20) of max */
    double thr_ratio = pow(10.0, -threshold_db / 20.0);
    double threshold = thr_ratio * mmax;

    /* Count peaks */
    int count = 0;
    for (int k = 1; k < Nh; k++) {
        if (mag[k] > threshold &&
            mag[k] > mag[k-1] && mag[k] > mag[k+1]) {
            count++;
        }
    }

    free(mag);
    return count;
}

/* ================================================================
 * pe_signal_design_frequencies
 *
 * Distributes n frequencies in [f_min, f_max] for optimal excitation.
 * Linear spacing: f_i = f_min + i * (f_max - f_min) / (n-1)
 * Log spacing:    f_i = f_min * (f_max/f_min)^(i/(n-1))
 *
 * Linear spacing maximizes uniformity; log spacing is better for
 * systems with dynamics spread across decades (common in practice).
 *
 * Also assigns Schroeder phases and uniform amplitudes.
 * ================================================================ */
void pe_signal_design_frequencies(pe_signal_spec_t *spec, int spacing_mode)
{
    if (!spec || spec->num_components <= 0) return;

    int n = spec->num_components;

    /* Allocate frequency, phase, amplitude arrays */
    free(spec->frequencies);
    free(spec->phases);
    free(spec->amplitudes);

    spec->frequencies = (double *)malloc((size_t)n * sizeof(double));
    spec->phases = (double *)malloc((size_t)n * sizeof(double));
    spec->amplitudes = (double *)malloc((size_t)n * sizeof(double));

    if (!spec->frequencies || !spec->phases || !spec->amplitudes) {
        free(spec->frequencies); free(spec->phases); free(spec->amplitudes);
        spec->frequencies = NULL; spec->phases = NULL; spec->amplitudes = NULL;
        return;
    }

    double fmin = spec->freq_min;
    double fmax = spec->freq_max;
    if (fmin <= 0.0) fmin = 0.01;
    if (fmax <= fmin) fmax = fmin * 10.0;

    for (int i = 0; i < n; i++) {
        double ratio = (n > 1) ? (double)i / (double)(n - 1) : 0.0;

        if (spacing_mode == 0) {
            /* Linear spacing */
            spec->frequencies[i] = fmin + ratio * (fmax - fmin);
        } else {
            /* Logarithmic spacing */
            spec->frequencies[i] = fmin * pow(fmax / fmin, ratio);
        }

        /* Schroeder phases for minimum crest factor */
        spec->phases[i] = -PE_PI * (double)(i * (i + 1)) / (double)n;

        /* Uniform amplitude */
        spec->amplitudes[i] = 1.0 / sqrt((double)n);
    }
}
