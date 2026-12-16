import os as _os
import sdds as _sdds
import matplotlib.pyplot as _plt
import numpy as _np

def _Locations(elegant_ps, element = None) :
    '''List of (title suffix, loaded particle file) to plot.

    elegant_ps : particle file or loaded sdds object -> only that one
                 .cen file of a run -> element = None: the first and the last
                 element with a particle (WATCH) file, in beamline order;
                 element = "NAME": that element'''
    if not isinstance(elegant_ps, str) or not elegant_ps.endswith(".cen") :
        if element is not None :
            raise ValueError("element needs the .cen file of the run, not a particle file")
        if not isinstance(elegant_ps, str) :
            return [("", elegant_ps)]
        return [(" at " + _os.path.basename(elegant_ps), _sdds.load(elegant_ps))]

    folder = _os.path.dirname(elegant_ps) or "."
    names  = _sdds.load(elegant_ps).getColumnValueList("ElementName")
    saved  = [n for n in dict.fromkeys(names) if _os.path.isfile(_os.path.join(folder, n + ".sdds"))]
    if not saved :
        raise ValueError(f"no particle files next to {elegant_ps}")

    if element is None :
        chosen = list(dict.fromkeys([saved[0], saved[-1]]))
    else :
        element = element.upper().replace("_", "-")
        if element not in saved :
            raise ValueError(f"no particle file for '{element}'. Available: {saved}")
        chosen = [element]

    return [(" at " + n, _sdds.load(_os.path.join(folder, n + ".sdds"))) for n in chosen]


def AllPS(elegant_ps, element = None, nbins = None) :
    '''Phase space in the same two figures as Bdsim.AllPS: "Coordinates at" and
    "Correlations at". With a .cen file the start and the end of the run are
    plotted separately, or one chosen element (see _Locations).'''
    for name, ps in _Locations(elegant_ps, element) :
        _AllPSOne(ps, name, nbins)


def _AllPSOne(elegant_ps, name, nbins) :
    '''The two figures for one loaded particle file.
    Drawn here with matplotlib because pybdsim is not available in Docker.'''

    column = lambda n : _np.array(elegant_ps.getColumnValueList(n))

    x, y   = column("x"), column("y")
    xp, yp = column("xp"), column("yp")
    t      = column("t") * 1e9                                   # s -> ns
    energy = _np.sqrt(column("p")**2 + 1) * 0.00051099895        # beta gamma -> total energy [GeV]
    z      = _np.zeros_like(x)                                   # a particle file is one plane: z = 0
    zp     = 1 / _np.sqrt(1 + xp**2 + yp**2)

    if nbins is None :
        nbins = int(_np.ceil(25 * (len(x) / 100.)**0.2))         # same rule as pybdsim

    # figure 1: one histogram per coordinate
    coords = [(x, "X (m)"), (y, "Y (m)"), (z, "Z (m)"), (energy, "E (GeV)"),
              (xp, r"X$^{\prime}$"), (yp, r"Y$^{\prime}$"), (zp, r"Z$^{\prime}$"), (t, "T (ns)")]
    f1 = _plt.figure(figsize = (12, 6))
    for i, (v, label) in enumerate(coords) :
        ax = f1.add_subplot(2, 4, i + 1)
        ax.hist(v, nbins)
        ax.set_xlabel(label)
    f1.suptitle("Coordinates" + name, fontsize = "xx-large")
    f1.tight_layout()

    # figure 2: 2D correlations
    pairs = [(x, xp, "X (m)", r"X$^{\prime}$"),
             (y, yp, "Y (m)", r"Y$^{\prime}$"),
             (xp, yp, r"X$^{\prime}$", r"Y$^{\prime}$"),
             (x, y, "X (m)", "Y (m)"),
             (energy, x, "Energy (GeV)", "X (m)"),
             (energy, y, "Energy (GeV)", "Y (m)")]
    f2 = _plt.figure(figsize = (10, 6))
    for i, (u, v, ulabel, vlabel) in enumerate(pairs) :
        ax = f2.add_subplot(2, 3, i + 1)
        ax.hist2d(u, v, bins = nbins, cmin = 1)
        ax.set_xlabel(ulabel)
        ax.set_ylabel(vlabel)
    f2.suptitle("Correlations" + name, fontsize = "xx-large")
    f2.tight_layout()

def AllTwi(elegant_twi, start_element = None, end_element = None) :
    '''Plot elegant twiss (input and watch)'''

    if isinstance(elegant_twi, str) :
        elegant_twi = _sdds.load(elegant_twi)

    _plt.subplot(5,1,1)
    Beta(elegant_twi, start_element=start_element, end_element=end_element, vertical_stack=True)

    _plt.subplot(5,1,2)
    Alpha(elegant_twi, start_element=start_element, end_element=end_element, vertical_stack=True)

    _plt.subplot(5,1,3)
    Psi(elegant_twi, start_element=start_element, end_element=end_element, vertical_stack=True)

    _plt.subplot(5,1,4)
    Eta(elegant_twi, start_element=start_element, end_element=end_element, vertical_stack=True)

    _plt.subplot(5,1,5)
    Energy(elegant_twi, start_element=start_element, end_element=end_element, vertical_stack=True)


def _getRangeIndices(names, start_element, end_element) :
    if start_element is not None and start_element != "" :
        i_start = _np.where(names == start_element)[0][0]
    else :
        i_start = 0

    if end_element is not None and end_element != "" :
        i_end = _np.where(names == end_element)[0][0]
    else :
        i_end = len(names)

    return i_start, i_end

def Machine(elegant_ele, vertical_stack = False) :
    pass

def Beta(elegant_twi, start_element = None, end_element = None, vertical_stack = False) :

    if isinstance(elegant_twi, str) :
        elegant_twi = _sdds.load(elegant_twi)

    s = _np.array(elegant_twi.getColumnValueList('s'))
    names = _np.array(elegant_twi.getColumnValueList('ElementName'))
    if 'betaxBeam' in elegant_twi.getColumnNames() :   # .sig file: actual bunch
        betax = _np.array(elegant_twi.getColumnValueList('betaxBeam'))
        betay = _np.array(elegant_twi.getColumnValueList('betayBeam'))
        tag = 'Elegant'
    else :                                          # .twi file: design optics
        betax = _np.array(elegant_twi.getColumnValueList('betax'))
        betay = _np.array(elegant_twi.getColumnValueList('betay'))
        tag = 'Elegant design'

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],betax[i_start:i_end], label=tag + r' $\beta_x$')
    _plt.plot(s[i_start:i_end],betay[i_start:i_end], label=tag + r' $\beta_y$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")
    _plt.ylabel(r'$\beta_{x,y}$ [m]')
    _plt.legend()

def Alpha(elegant_twi, start_element = None, end_element = None, vertical_stack = False) :
    if isinstance(elegant_twi, str) :
        elegant_twi = _sdds.load(elegant_twi)

    s = _np.array(elegant_twi.getColumnValueList('s'))
    names = _np.array(elegant_twi.getColumnValueList('ElementName'))
    if 'alphaxBeam' in elegant_twi.getColumnNames() :   # .sig file: actual bunch
        alphax = _np.array(elegant_twi.getColumnValueList('alphaxBeam'))
        alphay = _np.array(elegant_twi.getColumnValueList('alphayBeam'))
        tag = 'Elegant'
    else :                                          # .twi file: design optics
        alphax = _np.array(elegant_twi.getColumnValueList('alphax'))
        alphay = _np.array(elegant_twi.getColumnValueList('alphay'))
        tag = 'Elegant design'

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],alphax[i_start:i_end], label=tag + r' $\alpha_x$')
    _plt.plot(s[i_start:i_end],alphay[i_start:i_end], label=tag + r' $\alpha_y$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(r'$\alpha_{x,y}$')
    _plt.legend()

def Psi(elegant_twi, start_element = None, end_element = None, vertical_stack = False) :
    if isinstance(elegant_twi, str) :
        elegant_twi = _sdds.load(elegant_twi)

    s = _np.array(elegant_twi.getColumnValueList('s'))
    names = _np.array(elegant_twi.getColumnValueList('ElementName'))
    psix = _np.array(elegant_twi.getColumnValueList('psix'))/_np.pi
    psiy = _np.array(elegant_twi.getColumnValueList('psiy'))/_np.pi

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],psix[i_start:i_end], label=r'Elegant $\psi_x [\pi]$')
    _plt.plot(s[i_start:i_end],psiy[i_start:i_end], label=r'Elegant $\psi_y [\pi]$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")
    _plt.ylabel(r'$\psi_{x,y} [\pi]$ ')
    _plt.legend()

def Eta(elegant_twi, start_element = None, end_element = None, vertical_stack = False) :
    if isinstance(elegant_twi, str) :
        elegant_twi = _sdds.load(elegant_twi)

    s = _np.array(elegant_twi.getColumnValueList('s'))
    names = _np.array(elegant_twi.getColumnValueList('ElementName'))
    if 's16' in elegant_twi.getColumnNames() :   # .sig file: actual bunch
        sd2  = _np.array(elegant_twi.getColumnValueList('Sdelta'))**2
        etax = _np.array(elegant_twi.getColumnValueList('s16'))/sd2     # <x delta>/<delta^2>
        etay = _np.array(elegant_twi.getColumnValueList('s36'))/sd2
        tag = 'Elegant'
    else :                                          # .twi file: design optics
        etax = _np.array(elegant_twi.getColumnValueList('etax'))
        etay = _np.array(elegant_twi.getColumnValueList('etay'))
        tag = 'Elegant design'

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],etax[i_start:i_end], label=tag + r' $\eta_x$')
    _plt.plot(s[i_start:i_end],etay[i_start:i_end], label=tag + r' $\eta_y$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(r'$\eta_{x,y}$ [m]')
    _plt.legend()

def Energy(elegant_twi, start_element = None, end_element = None, vertical_stack = False) :
    if isinstance(elegant_twi, str) :
        elegant_twi = _sdds.load(elegant_twi)

    s = _np.array(elegant_twi.getColumnValueList('s'))
    names = _np.array(elegant_twi.getColumnValueList('ElementName'))
    if 'pCentral' in elegant_twi.getColumnNames() :   # .cen file: actual mean energy
        bg     = _np.array(elegant_twi.getColumnValueList('pCentral')) * (1 + _np.array(elegant_twi.getColumnValueList('Cdelta')))
        energy = _np.sqrt(bg**2 + 1)                  # gamma, as in Bdsim.Energy
        label, ylabel = r'Elegant $\gamma$', r'$\gamma$'
    else :                                            # .twi file: design momentum
        energy = _np.array(elegant_twi.getColumnValueList('pCentral0'))
        label, ylabel = r'Elegant design $p_0$', r'$\beta\gamma$'

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],energy[i_start:i_end], label=label)

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(ylabel)
    _plt.legend()
def EtaP(elegant_twi, start_element = None, end_element = None, vertical_stack = False) :
    '''Plot dispersion derivative from a .twi file'''
    if isinstance(elegant_twi, str) :
        elegant_twi = _sdds.load(elegant_twi)

    s = _np.array(elegant_twi.getColumnValueList('s'))
    names = _np.array(elegant_twi.getColumnValueList('ElementName'))
    if 's26' in elegant_twi.getColumnNames() :   # .sig file: actual bunch
        sd2   = _np.array(elegant_twi.getColumnValueList('Sdelta'))**2
        etaxp = _np.array(elegant_twi.getColumnValueList('s26'))/sd2    # <x' delta>/<delta^2>
        etayp = _np.array(elegant_twi.getColumnValueList('s46'))/sd2
        tag = 'Elegant'
    else :                                          # .twi file: design optics
        etaxp = _np.array(elegant_twi.getColumnValueList('etaxp'))
        etayp = _np.array(elegant_twi.getColumnValueList('etayp'))
        tag = 'Elegant design'

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],etaxp[i_start:i_end], label=tag + r" $\eta'_x$")
    _plt.plot(s[i_start:i_end],etayp[i_start:i_end], label=tag + r" $\eta'_y$")

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(r"$\eta'_{x,y}$")
    _plt.legend()

def Sigma(elegant_sig, start_element = None, end_element = None, vertical_stack = False) :
    '''Plot rms beam size from a .sig file'''
    if isinstance(elegant_sig, str) :
        elegant_sig = _sdds.load(elegant_sig)

    s = _np.array(elegant_sig.getColumnValueList('s'))
    names = _np.array(elegant_sig.getColumnValueList('ElementName'))
    sx = _np.array(elegant_sig.getColumnValueList('Sx'))
    sy = _np.array(elegant_sig.getColumnValueList('Sy'))

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],sx[i_start:i_end], label=r'Elegant $\sigma_x$')
    _plt.plot(s[i_start:i_end],sy[i_start:i_end], label=r'Elegant $\sigma_y$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(r'$\sigma_{x,y}$ [m]')
    _plt.legend()

def SigmaP(elegant_sig, start_element = None, end_element = None, vertical_stack = False) :
    '''Plot rms beam divergence from a .sig file'''
    if isinstance(elegant_sig, str) :
        elegant_sig = _sdds.load(elegant_sig)

    s = _np.array(elegant_sig.getColumnValueList('s'))
    names = _np.array(elegant_sig.getColumnValueList('ElementName'))
    sxp = _np.array(elegant_sig.getColumnValueList('Sxp'))
    syp = _np.array(elegant_sig.getColumnValueList('Syp'))

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],sxp[i_start:i_end], label=r"Elegant $\sigma_{x'}$")
    _plt.plot(s[i_start:i_end],syp[i_start:i_end], label=r"Elegant $\sigma_{y'}$")

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(r"$\sigma_{x',y'}$ [rad]")
    _plt.legend()

def Emittance(elegant_sig, start_element = None, end_element = None, vertical_stack = False) :
    '''Plot normalised, dispersion-corrected emittance from a .sig file'''
    if isinstance(elegant_sig, str) :
        elegant_sig = _sdds.load(elegant_sig)

    s = _np.array(elegant_sig.getColumnValueList('s'))
    names = _np.array(elegant_sig.getColumnValueList('ElementName'))
    ecnx = _np.array(elegant_sig.getColumnValueList('ecnx'))*1e6   # m rad -> mm mrad
    ecny = _np.array(elegant_sig.getColumnValueList('ecny'))*1e6

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],ecnx[i_start:i_end], label=r'Elegant $\epsilon_{n,x}$')
    _plt.plot(s[i_start:i_end],ecny[i_start:i_end], label=r'Elegant $\epsilon_{n,y}$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(r'$\epsilon_{n}$ [mm mrad]')
    _plt.legend()

def EmittanceGeometric(elegant_sig, start_element = None, end_element = None, vertical_stack = False) :
    '''Plot geometric, dispersion-corrected emittance from a .sig file'''
    if isinstance(elegant_sig, str) :
        elegant_sig = _sdds.load(elegant_sig)

    s = _np.array(elegant_sig.getColumnValueList('s'))
    names = _np.array(elegant_sig.getColumnValueList('ElementName'))
    ecx = _np.array(elegant_sig.getColumnValueList('ecx'))
    ecy = _np.array(elegant_sig.getColumnValueList('ecy'))

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],ecx[i_start:i_end], label=r'Elegant $\epsilon_x$')
    _plt.plot(s[i_start:i_end],ecy[i_start:i_end], label=r'Elegant $\epsilon_y$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(r'$\epsilon_{x,y}$ [m rad]')
    _plt.legend()

def Mean(elegant_cen, start_element = None, end_element = None, vertical_stack = False) :
    '''Plot beam centroid position from a .cen file'''
    if isinstance(elegant_cen, str) :
        elegant_cen = _sdds.load(elegant_cen)

    s = _np.array(elegant_cen.getColumnValueList('s'))
    names = _np.array(elegant_cen.getColumnValueList('ElementName'))
    cx = _np.array(elegant_cen.getColumnValueList('Cx'))
    cy = _np.array(elegant_cen.getColumnValueList('Cy'))

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],cx[i_start:i_end], label=r'Elegant $\langle x \rangle$')
    _plt.plot(s[i_start:i_end],cy[i_start:i_end], label=r'Elegant $\langle y \rangle$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel(r'$\langle x,y \rangle$ [m]')
    _plt.legend()

def Npart(elegant_cen, start_element = None, end_element = None, vertical_stack = False) :
    '''Plot number of surviving particles from a .cen file'''
    if isinstance(elegant_cen, str) :
        elegant_cen = _sdds.load(elegant_cen)

    s = _np.array(elegant_cen.getColumnValueList('s'))
    names = _np.array(elegant_cen.getColumnValueList('ElementName'))
    n = _np.array(elegant_cen.getColumnValueList('Particles'))

    # find indicies
    i_start, i_end = _getRangeIndices(names, start_element, end_element)

    _plt.plot(s[i_start:i_end],n[i_start:i_end], label=r'Elegant $N$')

    if vertical_stack :
        _plt.xlabel('')
        _plt.gca().xaxis.set_visible(False)
    else :
        _plt.xlabel("s [m]")

    _plt.ylabel("number of particles")
    _plt.legend()

def LongitudinalPS(elegant_ps, element = None, nbins = 100) :
    '''Longitudinal phase space (t - <t> vs p - <p>), one figure per location.
    With a .cen file: start and end of the run, or one chosen element.'''
    for name, ps in _Locations(elegant_ps, element) :
        t = _np.array(ps.getColumnValueList("t"))
        p = _np.array(ps.getColumnValueList("p"))

        t = (t - t.mean())/1e-15                   # s -> fs
        p = (p - p.mean())*0.51099895              # beta gamma -> MeV/c

        _plt.figure(figsize = (6, 5))
        _plt.hist2d(t, p, bins = nbins)
        _plt.xlabel(r"$t - \langle t \rangle$ / fs")
        _plt.ylabel(r"$p - \langle p \rangle$ / MeV")
        _plt.title("Longitudinal" + name)
        _plt.colorbar(label = "count")
        _plt.tight_layout()
