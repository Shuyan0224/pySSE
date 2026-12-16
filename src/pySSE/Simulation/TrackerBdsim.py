import h5py
import pySSE
import pybdsim
import numpy as np
import sdds
from scipy import constants
from pathlib import Path
import os
import re
class Bdsim_runner():
    def __init__(self, inputdir, name, run_dir,n_marco_particles=10000, s_start=0.0):
        self.name = name
        self.run_dir = run_dir
        input_comp = f"{inputdir}/{name}_components.gmad"
        input_seq = f"{inputdir}/{name}_sequence.gmad"
        with open(input_comp, 'r') as r:
            self.components = r.read()
        with open(input_seq, 'r') as r:
            self.sequence = r.read()
        self.n_marco_particles = n_marco_particles
        self.s_start = s_start  # S where this segment starts [m]
        self.z0 = 0.0           # bunch time offset inside the userfile, as a length [m]
        self.charge = None      # bunch charge entering this segment [C] (BDSIM itself does not use it)
        self.n_in = 0           # number of particles entering this segment

        # Counterpart of elegant_lte / elegant_ele:
        # read the .gmad files (components / sequence / beam / main) and keep them as an object
        # keep the command and parameters needed by pybdsim.Run.Bdsim (ngenerate etc.)

    def set_input_gmad(self, beam_file):
        # first segment: the beam is an existing gmad file (Twiss beam)
        with open(beam_file) as f:
            content = f.read()
        content = re.sub(r'[!%].*', '', content)
        content = re.sub(r'&\s*\n', ' ', content)

        self.beam = pybdsim.Beam.Beam()
        for kv in re.findall(r'(\w+)\s*=\s*([^,;\n]+)', content):
            key, val = kv
            self.beam[key] = val.strip()
        self.charge = None
        self.detect = False

    def set_input_sdds(self, sddsfile):
        # end of the acceleration: use the Elegant particles (not Twiss)
        self.coordinates = pySSE.Converters.elegant2bdsim_particles(sddsfile)
        # userfile uses the relative time dt; the distance already travelled is t - dt
        f = sdds.load(sddsfile)
        t = np.array(f.getColumnValueList("t"))
        dt = np.array(f.getColumnValueList("dt"))
        self.s_start = constants.c * np.mean(t - dt)
        self.z0 = constants.c * np.mean(dt)
        self.charge = f.getParameterValueList("Charge")[0] if "Charge" in f.getParameterNames() else None
        self.n_in = len(self.coordinates)
        self.detect = True

    def set_input_h5(self, input_particle, z_offset=0.0):
        # after the plasma: use the particles converted by fbpic2bdsim
        self.input = input_particle
        # incoming z is the absolute position: take it out of the particle times
        it = list(input_particle["data"].keys())[0]
        z = input_particle[f"data/{it}/particles/beam/position/z"][:]
        self.s_start = np.mean(z)
        self.z0 = 0.0
        self.coordinates = pySSE.Converters.fbpic2bdsim(input_particle, z_offset - self.s_start)
        self.charge = np.sum(input_particle[f"data/{it}/particles/beam/weighting"][:]) * constants.e
        self.n_in = len(self.coordinates)
        self.detect = True

    def set_input(self, input_particle, z_offset=0.0):
        # dispatch on the type / file extension to one of the three methods above
        if isinstance(input_particle, str) and input_particle.endswith('.gmad'):
            self.set_input_gmad(input_particle)
        elif isinstance(input_particle, str) and input_particle.endswith('.sdds'):
            self.set_input_sdds(input_particle)
        elif isinstance(input_particle, h5py.File):
            self.set_input_h5(input_particle, z_offset)
        else:
            raise ValueError(f"Unrecognised input type: {type(input_particle)}. "
                              "Expected .gmad path, .sdds path, or h5py.File object.")

    # ---------- write, run, read ----------

    def write_bdsim_input(self):
        os.makedirs(self.run_dir, exist_ok=True)
        filepath1 = os.path.join(self.run_dir, f'{self.name}_components.gmad')
        filepath2 = os.path.join(self.run_dir, f'{self.name}_sequence.gmad')
        filepath3 = os.path.join(self.run_dir, f'{self.name}_beam.gmad')
        filepath4 = os.path.join(self.run_dir, f'{self.name}_userfile.dat')
        filepath_main = os.path.join(self.run_dir, f'{self.name}.gmad')

        with open(filepath1, 'w') as f:
            f.write(self.components)
        with open(filepath2, 'w') as f:
            f.write(self.sequence)

        if self.detect == True:
            # beam from particles (both set_input_sdds and set_input_h5 end up here)
            pybdsim.Beam.WriteUserFile(filepath4, self.coordinates, formats=".15e")
            b = pybdsim.Beam.Beam()
            b.SetDistributionType("userfile")
            P_mean = np.mean([row[5] for row in self.coordinates])
            b.SetEnergy(P_mean, "GeV")
            b['distrFile'] = f'"{self.name}_userfile.dat"'
            b['distrFileFormat'] = '"x[m]:xp[rad]:y[m]:yp[rad]:t[ns]:P[GeV]"'
            b.WriteToFile(filepath3)
        else:
            # beam is the Twiss object parsed by set_input_gmad
            self.beam.WriteToFile(filepath3)

        with open(filepath_main, 'w') as f:
            f.write(f"include {self.name}_components.gmad;\n")
            f.write(f"include {self.name}_sequence.gmad;\n")
            f.write(f"include {self.name}_beam.gmad;\n\n")
            f.write("sample, all;\n")
            f.write(f"option, beamlineS={self.s_start}*m;\n")

    def run(self):
        main_gmad = os.path.join(self.run_dir, f'{self.name}.gmad')
        if self.detect:
            ngenerate = len(self.coordinates)
        else:
            ngenerate = self.n_marco_particles
        result = pybdsim.Run.Bdsim(main_gmad, self.name, ngenerate=ngenerate)
        print(result)

    def get_output(self, sampler_name=None):
        path = str(max(Path(self.run_dir).glob("*.root"), key=lambda f: f.stat().st_mtime))
        print(path)
        if sampler_name is None:
            o = pybdsim.DataPandas.BDSIMOutput(path)
            sampler_name = o.get_sampler_names()[-1]  # take the last sampler
            print(f"Using last sampler: {sampler_name}")
        data = pySSE.Converters.bdsim2fbpic(path, sampler_name)
        # back to absolute z; float64 needed, float32 only resolves ~8 um at 70 m
        data["z"] = np.asarray(data["z"], dtype=np.float64) + (self.s_start - self.z0)
        # pass the charge on, reduced by the fraction of particles lost in this segment
        if self.charge is not None:
            data["charge"] = self.charge * len(data["x"]) / self.n_in
        return data

    def track(self, particles, sampler_name=None, z_offset=0.0):
        self.set_input(particles, z_offset)
        self.write_bdsim_input()
        self.run()
        output = self.get_output(sampler_name)
        return output
