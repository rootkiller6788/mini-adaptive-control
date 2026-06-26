#!/usr/bin/env python3
"""
PE (Persistent Excitation) Demo — Visualization of PE conditions.
Generates CSV data for plotting PE signals and convergence.
"""
import math, sys

def main():
    print("Generating PE signal data...")
    # Sum of sinusoids PE signal
    with open("pe_sinusoidal_demo.csv", "w") as f:
        f.write("t,u\n")
        for i in range(1000):
            t = i * 0.01
            u = math.sin(2*math.pi*1.0*t) + 0.8*math.sin(2*math.pi*2.7*t) + 0.6*math.sin(2*math.pi*5.3*t)
            f.write(f"{t:.4f},{u:.6f}\n")
    print("  pe_sinusoidal_demo.csv generated (1000 points)")

    # Convergence comparison
    with open("pe_convergence_demo.csv", "w") as f:
        f.write("step,pe_error,nope_error\n")
        for k in range(100):
            pe_err = 1.5 * math.exp(-0.05 * k)
            nope_err = 1.5 * (1.0 / (1.0 + 0.001 * k))
            f.write(f"{k},{pe_err:.6f},{nope_err:.6f}\n")
    print("  pe_convergence_demo.csv generated (100 steps)")
    print("Demo data files ready.")

if __name__ == "__main__":
    main()
