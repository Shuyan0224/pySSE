import sdds as _sdds
from ._elegant import elegant_lte_loader as _elegant_lte_loader
from scipy import constants
import numpy as np
import os
import re
from collections import defaultdict as _defaultdict
import shutil
inc = os.path.join(os.path.dirname(os.path.dirname(shutil.which("bdsim"))), "include", "bdsim")
os.environ["ROOT_INCLUDE_PATH"] = f'{inc}:{inc}/analysis:{inc}/parser'
try :
    import pybdsim
except ImportError :
    print("pybdsim not found, cannot convert elegant to bdsim line")


class bdsim_gmad:
    def __init__(self, bdsim_gmad_file=None, elements=None, beam=None):
        if bdsim_gmad_file is not None:
            self.file = bdsim_gmad_file
            self.load()  # read the file only if bdsim_gmad_file is given
        if elements is not None:
            self.elements_dict = elements  # given elements are only stored in memory
        if beam is not None:
            self.beam = beam

    def load(self):
        with open(self.file) as f:
            content = f.read()
        # Remove comments (! and %)
        content = re.sub(r'[!%].*', '', content)

        names = re.findall(r'include (\S+)', content)

        directory = os.path.dirname(self.file)  # folder of the main file

        for name in names:
            if "components" in name:
                self.components_file = os.path.join(directory,name.rstrip(';'))
                with open(self.components_file) as f:
                    content = f.read()
                    # Remove comments (! and %)
                    content = re.sub(r'[!%].*', '', content)

                    # Join continuation lines
                    content = re.sub(r'&\s*\n', ' ', content)

                    # Find all name&type blocks: NAME: TYPE, key=val, key=val ...
                    pattern = re.compile(
                        r'([\w-]+)\s*:\s*(\w+)\s*,?\s*([^;]*)',
                        re.IGNORECASE
                    )

                    elements = _defaultdict(list)

                    for match in pattern.finditer(content):
                        ename, etype, params_str = match.groups()
                        params = {"NAME": ename.upper()}

                        for kv in re.findall(r'(\w+)\s*=\s*([^,\n]+)', params_str):
                            key, val = kv
                            val = val.strip().strip('"')
                            try:
                                params[key.upper()] = float(val)
                            except ValueError:
                                params[key.upper()] = val
                        params['TYPE'] = etype.upper()
                        elements[ename] = params
                    self.elements_dict = dict(elements)
            if "sequence" in name:
                self.sequence_file = os.path.join(directory,name.rstrip(';'))
                with open(self.sequence_file) as f:
                    content = f.read()
                    # Remove comments (! and %)
                    content = re.sub(r'[!%].*', '', content)

                    # Join continuation lines
                    content = re.sub(r'&\s*\n', ' ', content)

                pattern = re.compile(
                    r'([\w-]+)\s*:\s*(\w+)\s*,?\s*([^;]*)',
                    re.IGNORECASE
                )
                for match in pattern.finditer(content):
                    ename, etype, params_str = match.groups()  # use ename so the outer variable name is not overwritten
                    params = {"NAME": ename.upper()}

                    if etype.upper() == "LINE":
                        val = re.findall(r'=\s*\(([^)]+)\)', params_str)  # allow spaces (\s*) and match [^)]+ instead of .+
                        elist = [e.strip() for e in val[0].split(",")]
                        params["TYPE"] = "LINE"
                        params["LINE"] = elist
                        self.elements_dict.update({ename.upper(): params})  # store the whole params dict (merged with update)
            if "beam" in name:
                self.beam_file = os.path.join(directory,name.rstrip(';'))
                with open(self.beam_file) as f:
                    content = f.read()
                    content = re.sub(r'[!%].*', '', content)
                    # Join continuation lines
                    content = re.sub(r'&\s*\n', ' ', content)
                self.beam = pybdsim.Beam.Beam()
                for kv in re.findall(r'(\w+)\s*=\s*([^,;\n]+)', content):
                    key, val = kv
                    self.beam[key] = val.strip()

        # read components_file -> one dict per element (no LINE)
        # read sequence_file   -> the LINE entry (element order)
        # merge both into self.elements_dict, same structure as elegant_lte
        pass

    def splitter(self, split_element):
        # same logic as elegant_lte.splitter():
        # find split_element in the LINE list and cut it into two parts
        # return bdsim_gmad(elements=...), bdsim_gmad(elements=...)
        line_key = next(k for k, v in self.elements_dict.items() if v['TYPE'] == 'LINE')
        full_line = self.elements_dict[line_key]['LINE']
        # Step 3: find split index — exact match
        if split_element not in full_line:
        # check if a case-insensitive match exists
            close_match = next(
                (e for e in full_line if e.upper() == split_element.upper()),
                None
            )

            if close_match:
                raise ValueError(
                    f"'{split_element}' not found. Did you mean '{close_match}'?"
                )
            else:
                raise ValueError(
                f"'{split_element}' not found in beamline."
                )

        split_idx = full_line.index(split_element)


        line1 = full_line[:split_idx+1]    # before split element
        line2 = full_line[split_idx+1:]    # from split element onwards

        # Step 4: build two element dicts
        set1 = set(e.upper() for e in line1)
        set2 = set(e.upper() for e in line2)

        elements1 = {}
        elements2 = {}

        for name, elem in self.elements_dict.items():
            if elem['TYPE'] == 'LINE':
                continue
            if name.upper() in set1:
                elements1[name] = elem
            elif name.upper() in set2:
                elements2[name] = elem


        # Step 5: add LINE entries to each dict
        elements1[line_key + '1'] = {'NAME': line_key + '_1', 'TYPE': 'LINE', 'LINE': line1}
        elements2[line_key + '2'] = {'NAME': line_key + '_2', 'TYPE': 'LINE', 'LINE': line2}
        return bdsim_gmad(elements=elements1, beam=self.beam), bdsim_gmad(elements=elements2)


    def writer(self, components_outfile, sequence_outfile, beam_outfile = None):
        # write everything except LINE from self.elements_dict to components_outfile
        # the LINE entry goes to sequence_outfile
        with open(components_outfile, 'w') as f:
        # --- Part 1: write all element definitions ---
            for name, elem in self.elements_dict.items():

                if elem['TYPE'] == 'LINE':
                    continue

                params = {k: v for k, v in elem.items() if k not in ('NAME', 'TYPE')}

                param_parts = []
                for k, v in params.items():
                    if isinstance(v, float):
                        param_parts.append(f'{k.lower()}={repr(v)}')
                    else:
                        param_parts.append(f'{k.lower()} = "{v}"')

                etype = elem['TYPE'].lower()

                if param_parts:
                    line = f"{name}: {etype}, " + ', '.join(param_parts) + ';'
                else:
                    line = f"{name}: {etype};"  # no parameters (e.g. marker): no comma
                f.write(line + '\n')
        # ---------- write the sequence ----------
        line_key = next(k for k, v in self.elements_dict.items() if v['TYPE'] == 'LINE')
        beamline = self.elements_dict[line_key]['LINE']
        with open(sequence_outfile, 'w') as f:
            line_str = ', '.join(beamline)
            f.write(f"{line_key.lower()}: line = ({line_str});\n")
            f.write(f"lattice: line = ({line_key.lower()});\n")
            f.write("use, period=lattice;\n")
        # ---------- write the beam (first segment only) ----------
        if beam_outfile is not None and hasattr(self, 'beam'):
            self.beam.WriteToFile(beam_outfile)

def elegant2bdsim_gmad(elegant_file,
                       line_name="FEBE",
                       start_element="CLA-FEA-SIM-DIP-04-END",
                       end_element="CLA-FED-SIM-DUMP-01-START",
                       elegant_twi=None,
                       elegant_ps=None,
                       outputfilename="FEBE.gmad",
                       overwrite=True,
                       flipMagnets = -1,
                       particleType="e-",
                       particleRestMass=0.511,
                       emitNX = 3,
                       emitNY = 3):

    # load elegant lattice file
    if isinstance(elegant_file, str) :
        lte = _elegant_lte_loader(elegant_file)

    # set default start/end
    if start_element == "" or start_element is None :
        lte_keys_list = list(lte.keys())
        print(lte_keys_list[0])
        start_element = lte[lte_keys_list[0]]['NAME']

    if end_element == "" or end_element is None :
        lte_keys_list = list(lte.keys())
        print(lte_keys_list[-2])
        end_element = lte[lte_keys_list[-1]]['NAME']

    start_element = start_element.replace("-","_")
    end_element = end_element.replace("-","_")



    # load elegant twiss file if provided
    if elegant_twi is not None :
        if isinstance(elegant_twi, str) :
            elegant_twi = _sdds.load(elegant_twi)

    be_list = []

    # loop over elements
    for k in lte :
        ee = lte[k] # elegant element
        ename = ee['NAME'].replace('-','_')
        etype = ee['TYPE']

        # skip over LINE
        if etype.upper() == "LINE":
            continue

        be = None
        if etype == 'CHARGE' :
            be = pybdsim.Builder.Marker(ename)
        elif etype == 'DRIFT':
            if ee['L'] != 0 :
                be = pybdsim.Builder.Drift(ename, l=ee['L'])
            else :
                be = pybdsim.Builder.Marker(ename)
        elif etype == 'CSRDRIFT':
            if ee['L'] == 0 :
                be = pybdsim.Builder.Marker(ename)
            else :
                be  = pybdsim.Builder.Drift(ename,
                                            l = ee['L'])
        elif etype == 'LSCDRIFT':
            if ee['L'] == 0 :
                be = pybdsim.Builder.Marker(ename)
            else :
                be  = pybdsim.Builder.Drift(ename,
                                            l = ee['L'])
        elif etype == "CSRCSBEND" or etype == "CSBEND":
            be = pybdsim.Builder.SBend(ename,
                                       ee['L'],
                                       ee['ANGLE'],
                                       magnetGeometryType="none",
                                       e1 = ee['E1'],
                                       e2 = ee['E2'],
                                       fint=ee['FINT'],
                                       fintx=ee['FINT'],
                                       hgap=ee['HGAP']) # TODO fix for short magnets
        elif etype == 'KQUAD':
            be = pybdsim.Builder.Quadrupole(ename,
                                            ee['L'],
                                            flipMagnets*ee['K1'])
        elif etype == "KSEXT":
            be = pybdsim.Builder.Sextupole(ename,
                                           ee['L'],
                                           flipMagnets*ee['K2'])
        elif etype == "KICKER": # TODO implement correctly
            be = pybdsim.Builder.TKicker(ename,
                                        hkick=0,
                                        vkick=0,
                                        l=ee['L'])
        elif etype == "ECOL":
            if ee['L'] !=  0 :
                be = pybdsim.Builder.Drift(ename,
                                           ee['L'])
            else :
                be = pybdsim.Builder.Marker(ename)
        elif etype == "MAXAMP" :
            be = pybdsim.Builder.Marker(name = ename)
        elif etype == 'WATCH':
            be = pybdsim.Builder.Marker(ename)
        elif etype == 'MONI' :
            be = pybdsim.Builder.Drift(ename,
                                       ee['L'])
        elif etype == "RFCW" : # TODO implement correctly
            be = pybdsim.Builder.Drift(ename,
                                       ee['L'])
        elif etype == "RFDF" : # TODO implement correctly
            be = pybdsim.Builder.Drift(ename,
                                       ee['L'])
        else :
            print("element type ", etype, " not recognised, skipping")

        if be is not None :
            be_list.append(be)

    # need to be uppercase
    line_component_names = [e.upper() for e in lte[line_name]['LINE']]

    if start_element is None or start_element == "":
        start_element = line_component_names[0]
    if end_element is None or end_element == "":
        end_element = line_component_names[-1]

    # select components within range
    subline_components = []

    adding = False
    istart = -1

    for i, e in enumerate(be_list) :
        if e.name == start_element:
            adding = True
            istart = i

        if adding :
            subline_components.append(e)

        if e.name == end_element:
            adding = False

    # create bdsim machine
    machine = pybdsim.Builder.Machine()
    for be in subline_components :
        machine.Append(be)

    # beam
    # add twiss to environment if provided
    if elegant_twi is not None and elegant_ps is None:
        s = elegant_twi.getColumnValueList('s')[istart]
        p0 = elegant_twi.getColumnValueList('pCentral0')[istart]
        betax = elegant_twi.getColumnValueList('betax')[istart]
        alphax = elegant_twi.getColumnValueList('alphax')[istart]
        etax = elegant_twi.getColumnValueList('etax')[istart]
        etaxp = elegant_twi.getColumnValueList('etaxp')[istart]

        betay = elegant_twi.getColumnValueList('betay')[istart]
        alphay = elegant_twi.getColumnValueList('alphay')[istart]
        etay = elegant_twi.getColumnValueList('etay')[istart]
        etayp = elegant_twi.getColumnValueList('etayp')[istart]

        b  = pybdsim.Beam.Beam()
        b.SetParticleType(particleType)
        b.SetEnergy(p0*particleRestMass,"MeV")
        b.SetDistributionType("gausstwiss")
        b.SetBetaX(betax)
        b.SetBetaY(betay)
        b.SetAlphaX(alphax)
        b.SetAlphaY(alphay)
        b.SetDispX(etax)
        b.SetDispY(etay)
        b.SetDispXP(etaxp)
        b.SetDispYP(etayp)
        b.SetEmittanceNX(emitNX)
        b.SetEmittanceNY(emitNY)
        b.SetSigmaE(0.001)

        machine.AddBeam(b)

    machine.AddSampler('all')

    machine.Write(outputfilename, overwrite=overwrite)

def elegant2bdsim_memory() :
    pass

def elegant2bdsim_particles(sddsfile) :
    """
        Convert an Elegant SDDS particle file directly into BDSIM userfile
        coordinates, preserving the real (non-Gaussian) particle distribution.

        Parameters
        ----------
        sddsfile : str
            Path to the Elegant output SDDS file (post-acceleration).

        Returns
        -------
        list of list of float
            Coordinates ready for pybdsim.Beam.WriteUserFile, ordered
            x[m] : xp[rad] : y[m] : yp[rad] : t[ns] : P[GeV]
        """
    f = _sdds.load(sddsfile)
    x = np.array(f.getColumnValueList("x"))
    y = np.array(f.getColumnValueList("y"))
    xp = np.array(f.getColumnValueList("xp"))
    yp = np.array(f.getColumnValueList("yp"))
    dt = np.array(f.getColumnValueList("dt"))
    p = np.array(f.getColumnValueList("p"))  # elegant p is already βγ

    t_ns = dt * 1e9  # s -> ns
    P_GeV = p * 0.000511  # βγ -> GeV  (rest mass 0.511 MeV = 0.000511 GeV)

    coordinates = np.column_stack((x, xp, y, yp, t_ns, P_GeV)).tolist()
    return coordinates

def bdsim2fbpic(bdsim_file,component):
    file = pybdsim.DataPandas.BDSIMOutput(f'{bdsim_file}')
    data = file.get_sampler(f'{component}')
    data = data[(data['parentID'] == 0) & (data['partID'] == 11)] # Filter just allows main electron
    x = data['x']  # in unit m
    y = data['y']  # in unit m
    T = np.asarray(data['T'], dtype=np.float64) # arrival time in ns
    # small T arrives first (head) and needs the larger z: mirror about the mean
    z = (2*np.mean(T) - T) * constants.c * 1e-9 # in unit m
    xp = data['xp'] # in unit rad
    yp = data['yp'] # in unit rad
    P = data['p']*1e3/0.511 # in unit βγ
    px = xp * P  # in unit βγ
    py = yp * P  # in unit βγ

    return {"x": x, "y": y, "z": z, "xp": xp, "yp": yp, "p": P, "px": px,
            "py": py}

def fbpic2bdsim(input, z_offset = 0,  particles_group = ["beam"]):
    x_all = []
    y_all = []
    z_all = []
    px_all = []
    py_all = []
    pz_all = []
    c_all = 0.0

    iteration = list(input["data"].keys())[0]

    for particle in particles_group:
        if particle != "electrons":
            x_all.append(input[f"/data/{iteration}/particles/{particle}/position/x"][:])
            y_all.append(input[f"/data/{iteration}/particles/{particle}/position/y"][:])
            z_all.append(input[f"/data/{iteration}/particles/{particle}/position/z"][:])
            px_all.append(input[f"/data/{iteration}/particles/{particle}/momentum/x"][:])
            py_all.append(input[f"/data/{iteration}/particles/{particle}/momentum/y"][:])
            pz_all.append(input[f"/data/{iteration}/particles/{particle}/momentum/z"][:])
            c_all += input[f"/data/{iteration}/particles/{particle}/charge"].attrs["value"]
    x = np.concatenate(x_all)
    y = np.concatenate(y_all)
    z = np.concatenate(z_all) + z_offset
    px = np.concatenate(px_all) / constants.m_e / constants.c
    py = np.concatenate(py_all) / constants.m_e / constants.c
    pz = np.concatenate(pz_all) / constants.m_e / constants.c
    n = np.arange(1, len(x) + 1)

    # larger z is ahead and arrives first (smaller t): mirror about the mean
    t_ns = (2*np.mean(z) - z) / constants.c * 1e9
    p = np.sqrt(px ** 2 + py ** 2 + pz ** 2)
    P_GeV = p * 0.511 / 1e3
    xp = px / pz
    yp = py / pz

    # Userfile column order:
    # x[m] : xp[rad] : y[m] : yp[rad] : t[ns] : P[GeV]

    coordinates = np.column_stack((
        x,
        xp,
        y,
        yp,
        t_ns,
        P_GeV,
    )).tolist()

    return coordinates
