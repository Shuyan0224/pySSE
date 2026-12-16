import matplotlib.pyplot as _plt
import numpy as _np
try :
    import pybdsim as _pybdsim
except ImportError :
    print("pybdsim not found, cannot plot bdsim output")
import os as _os
import subprocess as _subprocess
_ME = 0.000511
def _s(n) :
    '''ROOT returns names that are not plain str; normalise everything to str.'''
    return n.decode() if isinstance(n, bytes) else str(n)

def LoadOptics(bdsim_root, bdsim_optics = None, emittance_on_the_fly = True, rerun = False) :
    '''Run rebdsimOptics on a BDSIM output file and return the optics table
    (DataFrame) with a "name" column and normalised emittances.'''
    if bdsim_optics is None :
        bdsim_optics = _os.path.splitext(bdsim_root)[0] + "_optics.root"

    if rerun or not _os.path.isfile(bdsim_optics) :
        cmd = ["rebdsimOptics", bdsim_root, bdsim_optics]
        if emittance_on_the_fly :
            cmd.append("--emittanceOnTheFly")      # otherwise the emittance is just the first sampler's value
        _subprocess.call(cmd)

    po = _pybdsim.DataPandas.REBDSIMOptics(bdsim_optics).get_optics()

    names = ['Primary.'] + [_s(n) for n in
                            _pybdsim.DataPandas.BDSIMOutput(bdsim_root).get_sampler_names()]
    if len(po) != len(names) :
        raise ValueError(f"rows do not match: optics={len(po)}, samplers={len(names)}")
    po['name'] = names

    bg = po['Mean_E'] / _ME                         # Mean_E in GeV
    po['Emitt_nx'] = po['Emitt_x'] * bg             # geometric -> normalised
    po['Emitt_ny'] = po['Emitt_y'] * bg
    po['Sigma_Emitt_nx'] = po['Sigma_Emitt_x'] * bg # scale the error bars the same way
    po['Sigma_Emitt_ny'] = po['Sigma_Emitt_y'] * bg

    po.attrs['optics_file'] = bdsim_optics          # needed when drawing the lattice diagram
    po.attrs['root_file'] = bdsim_root              # needed for the particle plots
    return po


def _AsPo(x) :
    '''Accept po (DataFrame) or a raw BDSIM .root path, always return po.'''
    if isinstance(x, str) :
        return LoadOptics(x)
    return x


def _SPlot(po, series, ylabel, name, heading, survey, outputfilename) :
    '''Shared optics plotter in the style of pybdsim.Plot._MakePlotter:
    own figure, points with "N = ..." in the legend, a connecting line, and
    the machine lattice drawn on top.

    po      : DataFrame from LoadOptics, or a raw BDSIM .root path
    series  : list of (column, error_column_or_None, legend, colour, scale)
    ylabel  : y-axis label
    name    : matplotlib figure name
    heading : suptitle, only set when non-empty
    survey  : True -> use po.attrs['optics_file']; a path -> that file;
              None/False -> no lattice diagram
    '''
    po = _AsPo(po)

    s  = po['S'].values
    n0 = po['Npart'].values[0]                      # initial N, shown in the legend

    figure = _plt.figure(name, figsize = (9, 5))
    if heading :
        figure.suptitle(heading)

    for col, err, legend, colour, scale in series :
        d = po[col].values * scale
        label = f"{legend}; N = {n0:.1E}"
        if err is not None :
            _plt.errorbar(s, d, yerr = po[err].values * scale,
                          fmt = colour + '.', capsize = 3, label = label)
        else :
            _plt.plot(s, d, colour + '.', label = label)
        _plt.plot(s, d, colour)                     # connecting line, no label

    axes = _plt.gca()
    axes.set_xlabel("S / m")
    axes.set_ylabel(ylabel)
    axes.legend(loc = 'best')

    if survey is True :
        survey = po.attrs.get('optics_file')        # reuse the optics file as the lattice source
    if survey :
        _pybdsim.Plot.AddMachineLatticeFromSurveyToFigure(figure, survey)
    else :
        _plt.tight_layout()

    if outputfilename :
        _plt.savefig(outputfilename + '.pdf')
        _plt.savefig(outputfilename + '.png')

    return figure


def Emittance(po, survey = True, outputfilename = None) :
    '''Normalised, dispersion-corrected emittance vs S, in the same style as
    pybdsim.Plot.PlotEmittance (error bars, N in legend, lattice on top).'''
    series = [('Emitt_nx', 'Sigma_Emitt_nx', r'$\epsilon_{n,x}$', 'b', 1e6),   # m rad -> mm mrad
              ('Emitt_ny', 'Sigma_Emitt_ny', r'$\epsilon_{n,y}$', 'g', 1e6)]
    return _SPlot(po, series, r"$\epsilon_{n}$ / mm mrad",
                  "Emittance", "Dispersion-corrected normalised emittance",
                  survey, outputfilename)


def Energy(po, survey = True, outputfilename = None) :
    '''Lorentz factor gamma = Mean_E / m_e vs S (no error column).'''
    series = [('Mean_E', None, r'$\gamma$', 'b', 1.0 / _ME)]   # GeV -> gamma
    return _SPlot(po, series, r"$\gamma$",
                  "Energy", "", survey, outputfilename)


# ---------------------------------------------------------------------------
# Step 4: longitudinal phase space (the t-E plot pybdsim does not provide)
# ---------------------------------------------------------------------------

def _Locations(bdsim_root, element = None) :
    '''Sampler names to plot. element = None: the start ("Primary") and the end
    (last sampler) of the segment; element = "NAME": that sampler. Both
    CLA-FEA-... and CLA_FEA_... spellings are accepted.'''
    names = ["Primary"] + [_s(n) for n in _pybdsim.Data.Load(bdsim_root).GetSamplerNames()]

    if element is None :
        return [names[0], names[-1]]

    wanted = element.rstrip(".").upper().replace("-", "_")
    for n in names :
        if n.rstrip(".").upper() == wanted :
            return [n]
    raise ValueError(f"no sampler for '{element}' (zero-length markers have none). Available: {names}")


def _Sampler(bdsim_root, sampler = None) :
    '''Load one sampler's primary electrons from a raw BDSIM output file.

    bdsim_root : raw BDSIM output .root file
    sampler    : sampler name (trailing "." optional); None -> the last sampler
    returns    : dict of numpy arrays (x, xp, y, yp, T, p, energy, ...) for the
                 primary electrons only
    '''
    d     = _pybdsim.Data.Load(bdsim_root)
    names = [_s(n) for n in d.GetSamplerNames()]       # BDSIM sampler names (end with ".")

    if sampler is None :
        sampler = names[-1]                            # default: the last sampler in the line
    elif sampler != "Primary" and not sampler.endswith(".") :
        sampler = sampler + "."                        # BDSIM sampler names end with "."

    if sampler != "Primary" and sampler not in names :
        raise ValueError(f"sampler '{sampler}' not found; available: {names}")

    sd = _pybdsim.Data.SamplerData(d, samplerIndexOrName = sampler).data    # "Primary" = start

    primary_e = (sd['partID'] == 11) & (sd['parentID'] == 0)   # primary electrons only
    if not primary_e.any() :
        raise ValueError(f"no primary electrons in sampler '{sampler}'")

    return {k : v[primary_e] for k, v in sd.items() if len(v) == len(primary_e)}


def LongitudinalPS(po, element = None, nbins = 100, outputfilename = None) :
    '''2D longitudinal phase space of the primary electrons: arrival-time spread
    t - <t> (fs) vs momentum spread p - <p> (MeV). One figure per location:
    by default the start and the end of the segment, or one chosen element.

    pybdsim.Plot.PhaseSpaceFromFile draws x-xp / y-yp / E-x / E-y but not
    time-energy, so this fills the gap: it shows the bunch length and the
    chirp (energy vs arrival time), which matter for compression and plasma
    injection.'''
    po = _AsPo(po)
    root = po.attrs['root_file']

    for name in _Locations(root, element) :
        sd = _Sampler(root, name)

        t = (sd['T'] - sd['T'].mean()) * 1e6               # ns -> fs (BDSIM sampler T is in ns)
        p = (sd['p'] - sd['p'].mean()) * 1e3               # GeV -> MeV

        _plt.figure(figsize = (6, 5))
        _plt.hist2d(t, p, bins = nbins)
        _plt.xlabel(r"$t - \langle t \rangle$ / fs")
        _plt.ylabel(r"$p - \langle p \rangle$ / MeV")
        _plt.title("Longitudinal at " + name.rstrip("."))
        _plt.colorbar(label = "count")
        _plt.tight_layout()

        if outputfilename :
            out = f"{outputfilename}_{name.rstrip('.')}"
            _plt.savefig(out + '.pdf')
            _plt.savefig(out + '.png')


# ---------------------------------------------------------------------------
# Step 5: forward pybdsim's own plotters under names matching Elegant.py
# (implementation stays pybdsim's; we only rename the entry points)
# ---------------------------------------------------------------------------

def _Optics(po) :
    '''Return (optics, survey) for pybdsim's single-plot functions.'''
    po     = _AsPo(po)
    d      = _pybdsim.Data.Load(po.attrs['optics_file'])
    survey = d.model if hasattr(d, "model") and len(d.model) > 0 else None
    return d.optics, survey


def Beta(po, **kwargs) :
    '''Forward to pybdsim.Plot.PlotBeta (beta_x, beta_y vs S).'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)             # draw the lattice unless the caller overrides
    return _pybdsim.Plot.PlotBeta(optics, **kwargs)


def Alpha(po, **kwargs) :
    '''Forward to pybdsim.Plot.PlotAlpha (alpha_x, alpha_y vs S).'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)
    return _pybdsim.Plot.PlotAlpha(optics, **kwargs)


def Eta(po, **kwargs) :
    '''Dispersion D_x, D_y vs S. Forward to pybdsim.Plot.PlotDisp
    (named Eta to match Elegant.py).'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)
    return _pybdsim.Plot.PlotDisp(optics, **kwargs)


def Sigma(po, **kwargs) :
    '''Forward to pybdsim.Plot.PlotSigma (beam size sigma_x, sigma_y vs S).'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)
    return _pybdsim.Plot.PlotSigma(optics, **kwargs)


def EtaP(po, **kwargs) :
    '''Forward to pybdsim.Plot.PlotDispP.'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)
    return _pybdsim.Plot.PlotDispP(optics, **kwargs)


def SigmaP(po, **kwargs) :
    '''Forward to pybdsim.Plot.PlotSigmaP.'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)
    return _pybdsim.Plot.PlotSigmaP(optics, **kwargs)


def Mean(po, **kwargs) :
    '''Forward to pybdsim.Plot.PlotMean.'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)
    return _pybdsim.Plot.PlotMean(optics, **kwargs)


def Npart(po, **kwargs) :
    '''Forward to pybdsim.Plot.PlotNPart.'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)
    return _pybdsim.Plot.PlotNPart(optics, **kwargs)


def EmittanceGeometric(po, **kwargs) :
    '''Forward to pybdsim.Plot.PlotEmittance.'''
    optics, survey = _Optics(po)
    kwargs.setdefault("survey", survey)
    return _pybdsim.Plot.PlotEmittance(optics, **kwargs)


def AllTwi(po, **kwargs) :
    '''Forward to pybdsim.Plot.BDSIMOptics: every optics function in one report.
    Takes a file path (pybdsim loads it internally). Named AllTwi to match
    Elegant.py.'''
    po = _AsPo(po)
    return _pybdsim.Plot.BDSIMOptics(po.attrs['optics_file'], **kwargs)


def AllPS(po, element = None, outputfilename = None, **kwargs) :
    '''Forward to pybdsim.Plot.PhaseSpaceFromFile ("Coordinates at" and
    "Correlations at"). By default the start and the end of the segment are
    plotted separately, or one chosen element.'''
    po = _AsPo(po)
    root = po.attrs['root_file']

    for name in _Locations(root, element) :
        out = None if outputfilename is None else f"{outputfilename}_{name.rstrip('.')}"
        _pybdsim.Plot.PhaseSpaceFromFile(root, samplerIndexOrName = name, outputfilename = out, **kwargs)
