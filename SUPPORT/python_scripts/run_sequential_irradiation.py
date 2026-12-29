import os
import subprocess
import argparse
import numpy as np

def run_simulation(exe_path, ions=100, energy_kev=20, temp_k=300, flux=None, delta_t=None, 
                   box="150,150", tally_mode="planar", evol_mode=1):
    cmd = [
        exe_path,
        "--cumulative",
        "--ions", str(ions),
        "--energy", str(energy_kev),
        "--temp", str(temp_k),
        "--control-box", box,
        "--tally-mode", tally_mode,
        "--evol-mode", str(evol_mode)
    ]
    if flux is not None:
        cmd.extend(["--flux", str(flux)])
    elif delta_t is not None:
        cmd.extend(["--delta-t", str(delta_t)])

    print(f"Executing: {' '.join(cmd)}")
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"Error running simulation:\n{res.stderr}")
        return False
    print(res.stdout)
    return True

def main():
    parser = argparse.ArgumentParser(description="Run sequential high-dose cumulative radiation simulations")
    parser.add_argument("--exe", default="./build/Release/bca_simulator.exe", help="Path to bca_simulator executable")
    parser.add_argument("--ions", type=int, default=50, help="Number of sequential ions")
    parser.add_argument("--energy", type=float, default=20.0, help="Incident ion energy in keV")
    parser.add_argument("--temp", type=float, default=300.0, help="Temperature in Kelvin")
    parser.add_argument("--flux", type=float, default=1e14, help="Ion flux (ions/cm^2/s)")
    parser.add_argument("--box", default="150,150", help="Control box dimensions in Angstroms (Lx,Ly)")
    parser.add_argument("--tally", default="planar", choices=["planar", "hemisphere", "cylindrical"], help="Post-tally mode")
    parser.add_argument("--mode", default="flux", choices=["flux", "explicit"], help="Simulation mode")
    args = parser.parse_args()

    if args.mode == "flux":
        run_simulation(args.exe, ions=args.ions, energy_kev=args.energy, temp_k=args.temp, 
                       flux=args.flux, box=args.box, tally_mode=args.tally)
    else:
        run_simulation(args.exe, ions=args.ions, energy_kev=args.energy, temp_k=args.temp, 
                       delta_t=0.01, box=args.box, tally_mode=args.tally)

if __name__ == "__main__":
    main()
