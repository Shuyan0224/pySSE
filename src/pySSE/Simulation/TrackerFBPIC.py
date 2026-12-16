import warnings
import os
import numpy as np
import pySSE
import h5py
from scipy.constants import c, e, m_e, m_p, epsilon_0
from fbpic.main import Simulation
from fbpic.openpmd_diag import FieldDiagnostic, ParticleDiagnostic
from fbpic.lpa_utils.bunch import add_particle_bunch_gaussian
from fbpic.lpa_utils.bunch import add_particle_bunch_from_arrays
from fbpic.lpa_utils.laser import add_laser_pulse, GaussianLaser
from fbpic.openpmd_diag import SynchrotronRadiationDiagnostic

class Fbpic_runner:
    """
    Runs FBPIC plasma wakefield simulations as part of an S2E pipeline.

    Sets up and runs a particle-in-cell (PIC) simulation of a plasma
    wakefield accelerator using FBPIC. Handles plasma initialisation,
    beam injection, running the simulation, and returning output particles
    in OpenPMD HDF5 format.

    Parameters
    ----------
    outputdir : str
        Path to the directory where simulation output HDF5 files will
        be written.
    inject : {'none', 'driver', 'both', 'witness'}, optional
        What the input bunch is. It decides where the bunch and the moving
        window start (z = 0 is the plasma entrance, see set_layout):
        'driver'  - a driver, 3 sigma_z before the plasma,
        'witness' - the witness behind a driving laser (needs set_driver_laser),
        'both'    - driver and witness in one bunch: not written yet,
        'none'    - not written yet (default).
    diag_period : int, optional
        Number of steps between diagnostic outputs in run(); 0 (default) saves
        only the final step.
    use_cuda : bool, optional
        Run FBPIC on a GPU. Default is False.
    betatron : bool, optional
        If True, run() also computes the betatron radiation of the input bunch
        (10 eV - 20 keV, +-40 mrad) and saves it in <outputdir>/radiation.
        Default is False.

    Attributes
    ----------
    n0 : float
        Background plasma density [m^-3].
    lambda_p : float
        Plasma wavelength [m].
    omega_p : float
        Plasma frequency [rad/s].
    total_propagation : float
        Total propagation distance of the simulation [m].
    N_steps : int
        Total number of simulation time steps.
    write_dir : str
        Directory where output HDF5 files are written.
    sim : fbpic.Simulation
        The FBPIC simulation object.
    electrons : fbpic species
        Background plasma electron species.
    protons : fbpic species
        Background plasma ion (proton) species.
    beam : fbpic species
        Beam (driver) particle species.

    Examples
    --------
    # f = Fbpic_runner('/path/to/output', inject="driver")
    # f.set_plasma_density(1e22)
    # output = f.track(elegant_output_h5)
    """

    def __init__(self, outputdir, inject="none", betatron=False, diag_period=0, use_cuda=False):
        if inject not in ("none", "driver", "both", "witness"):
            raise ValueError(f"inject must be 'none', 'driver', 'both' or 'witness', not {inject!r}")
        self.inject = inject
        self.betatron = betatron       # if True, run() also computes the betatron radiation of the bunch
        self.separation = 0.5          # driver to witness distance [lambda_p], see set_bunch_separation
        self.period = diag_period      # steps between saves in run(); 0 = final step only
        self.a0 = None                 # no laser until set_driver_laser() is called
        # Only parameters are stored here. The FBPIC Simulation is built when
        # the bunch is given (set_input_...), so set_... calls made after
        # creating the runner do take effect.
        self.sim = None
        # Simulation parameters
        self.set_Sim_control(use_cuda=use_cuda)
        # Plasma parameters
        self.set_plasma_density(1e22)  # Background plasma density [m^-3] (example value)
        # Moving window domain size (meters)
        self.set_Moving_Window(1, 1, 341, 96) # in terms of plasma wavelength lambda_p (z = 0 is the plasma entrance)
        # Simulation time
        self.set_sim_length(2e-3)
        # Plasma parameters
        self.set_plasma_size(0, 2, 2, 4)
        self.ramp = (0, 0)           # (up, down) ramp lengths [m]; (0, 0) = uniform plasma
        # Beam parameters
        self.set_beam_charge(100) # in pC, used only if the input bunch carries no charge
        self.charge_set_by_user = False
        self.beam_z0_off = 0.0    # z shift applied to the input bunch
        # Moving window and diagnostic
        self.v_window = c
        self.write_dir = outputdir

    def _check_not_built(self):
        if self.sim is not None:
            raise RuntimeError("The simulation is already built: set solver, plasma and window "
                               "parameters before giving the bunch (or make a new Fbpic_runner).")

    def _build(self):
        """Create the Simulation with the current parameters (only once)."""
        if self.sim is None:
            if sum(self.ramp) > self.total_propagation:
                raise ValueError(f"The two ramps ({sum(self.ramp)*1e3:g} mm) are longer than the plasma "
                                 f"({self.total_propagation*1e3:g} mm, see set_sim_length)")
            if self.a0 is not None:
                self._laser_grid()
            self.initialise_plasma()
            self.sim.set_moving_window(v=self.v_window)
            if self.a0 is not None:
                self._add_laser()

    # --------------------
    # Simulation parameters
    # --------------------
    def set_Sim_control(self, use_cuda = False, n_order = -1, Nm = 2 ):
        """
                Set simulation control parameters.

                Sets CUDA usage, spectral solver order, and number of
                azimuthal modes.
        """
        self._check_not_built()
        self.use_cuda = use_cuda
        self.n_order = n_order  # Infinite-order solver
        self.Nm = Nm  # Azimuthal modes

    # --------------------
    # Set plasma density
    # --------------------
    def set_plasma_density(self, n0):
        """
       Set the background plasma density.

       Parameters
       ----------
       n0 : float
           Background plasma electron density [m^-3].
        """
        self._check_not_built()
        self.n0 = n0  # Background plasma density [m^-3] (example value)
        print(f"Plasma density: {self.n0} [m^-3]")
        # the window and plasma sizes are in units of lambda_p: update them
        self.get_lambda_p()
        if hasattr(self, "_window"):
            self.set_Moving_Window(*self._window)
        if hasattr(self, "_plasma"):
            self.set_plasma_size(*self._plasma)

    # --------------------
    # Calculating lambda_p
    # --------------------
    def get_lambda_p(self):
        """
        Calculate and store the plasma wavelength and frequency.

        Computes omega_p and lambda_p from the plasma density n0.
        Called by set_plasma_density().
        """
        self.omega_p = np.sqrt(self.n0 * e ** 2 / (m_e * epsilon_0))
        self.lambda_p = 2 * np.pi * c / self.omega_p
        print(f"lambda_p: {self.lambda_p*1e6} micron")

    # --------------------
    # Moving window domain size (meters)
    # --------------------
    def set_Moving_Window(self, zmax, rmax, Nz, Nr):
        """
        Set the moving window size and grid resolution.

        All spatial arguments are given in units of the plasma
        wavelength lambda_p.

        The position of the window is not set here: set_layout places its
        front 0.5 lambda_p ahead of the driver when the input bunch is given.

        Parameters
        ----------
        zmax : float
            Half-length of the moving window in units of lambda_p
            (the window is 2*zmax long).
        rmax : float
            Radial extent of the window in units of lambda_p.
        Nz : int
            Number of grid cells in the longitudinal direction.
        Nr : int
            Number of grid cells in the radial direction.
        """
        self._check_not_built()
        self._window = (zmax, rmax, Nz, Nr)
        self.window_length = 2 * zmax * self.lambda_p
        self.zmax = self.zmin = None   # set by set_layout
        self.rmax = rmax * self.lambda_p  # Radial extent = 1 plasma wavelength
        self.Nz = Nz
        self.Nr = Nr
        self.dz = self.window_length / self.Nz
        self.dr = self.rmax / self.Nr
        # More conservative time step
        self.dt = 0.5 * self.dz / c  # CFL condition for electromagnetic codes
        print(f"Moving window size {self.window_length*1e6}µm *{2*self.rmax*1e6}µm with {Nz} * {Nr} grids")
        if hasattr(self, "total_propagation"):
            self.set_sim_length(self.total_propagation)  # dt changed: update N_steps
    # --------------------
    # Simulation time
    # --------------------
    def set_sim_length(self, total_propagation):
        """
                Set the total propagation distance and calculate simulation steps.

                Parameters
                ----------
                total_propagation : float
                    Total distance the beam propagates through plasma [m].
                    This is also the length of the plasma, ramps included.

                N_steps : int
                    Total propagation steps.
        """
        self.total_propagation = total_propagation  # 20 cm
        self.t_final = self.total_propagation / c  # Time for window to travel 20 cm
        self.N_steps = int(self.t_final / self.dt)
        print(f"Simulation steps: {self.N_steps}")

    # --------------------
    # Plasma parameters
    # --------------------
    def set_plasma_size(self, p_zmin, p_nz, p_nr, p_nt):
        """
        Set the plasma extent and macro-particle grid resolution.

        Parameters
        ----------
        p_zmin : float
            Longitudinal start of the plasma in units of lambda_p.
            z = 0 is the plasma entrance, so the default is 0.
        p_nz : int
            Number of macro-particles per cell in the z direction.
        p_nr : int
            Number of macro-particles per cell in the r direction.
        p_nt : int
            Number of macro-particles per cell in the theta direction.
        """
        self._check_not_built()
        self._plasma = (p_zmin, p_nz, p_nr, p_nt)
        self.p_zmin = p_zmin * self.lambda_p
        self.p_zmax = np.inf  # the moving window keeps injecting plasma
        self.p_rmax = self.rmax  # Fill radial extent (1*lambda_p)
        self.p_nz = p_nz  # Further reduced particles
        self.p_nr = p_nr
        self.p_nt = p_nt
        print(f"Simulation start: {self.p_zmin}, with grids z: {self.p_nz}, r: {self.p_nr}, t: {self.p_nt}")

    # --------------------
    # Plasma density ramps
    # --------------------
    def set_plasma_ramp(self, ramp_up=1e-3, ramp_down=1e-3):
        """
        Give the plasma a linear up ramp at its start and a linear down ramp
        at its end.

        The plasma starts at p_zmin (see set_plasma_size) and its total length,
        ramps included, is the one given to set_sim_length; the plateau is
        what is left between the two ramps. Without this call the plasma is
        uniform.

        Parameters
        ----------
        ramp_up : float, optional
            Length of the up ramp [m]. Default is 1 mm.
        ramp_down : float, optional
            Length of the down ramp [m]. Default is 1 mm.
        """
        self._check_not_built()
        self.ramp = (ramp_up, ramp_down)
        print(f"Plasma ramp: up {ramp_up*1e3:g} mm, down {ramp_down*1e3:g} mm")

    def _dens_func(self, z, r):
        """Density relative to n0 (0 to 1) at position z, called by FBPIC."""
        up, down = self.ramp
        z0 = self.p_zmin                      # start of the up ramp
        z1 = z0 + up                          # start of the plateau
        z3 = z0 + self.total_propagation      # end of the plasma
        z2 = z3 - down                        # start of the down ramp
        n = np.zeros_like(z)
        part = (z >= z0) & (z < z1)
        n[part] = (z[part] - z0) / up
        part = (z >= z1) & (z < z2)
        n[part] = 1.0
        part = (z >= z2) & (z < z3)
        n[part] = (z3 - z[part]) / down
        return n

    # --------------------
    # Where the input bunch starts
    # --------------------
    def set_bunch_separation(self, separation):
        """
        Set the distance from the driver to the witness (inject='witness').

        Parameters
        ----------
        separation : float
            Distance in units of lambda_p. The default is 0.5.
        """
        self._check_not_built()
        self.separation = separation
        print(f"Bunch separation: {separation:g} lambda_p")

    def set_layout(self, sigma_z):
        """
        Decide from inject where the input bunch and the moving window start.

        Parameters
        ----------
        sigma_z : float
            RMS length of the input bunch [m].

        Returns
        -------
        float
            z of the centre of the input bunch at the start [m].
        """
        has_laser = self.a0 is not None

        if self.inject == "driver" and not has_laser:
            z_driver = self.p_zmin - 3 * sigma_z                    # the bunch is the driver
            z_start = z_driver

        elif self.inject == "witness" and has_laser:
            z_driver = self.p_zmin - 3 * self.ctau / np.sqrt(2)     # the laser is the driver
            z_start = z_driver - self.separation * self.lambda_p    # the bunch is behind the laser
            self.z_laser = z_driver                                 # used when the laser is added

        elif self.inject in ("none", "both"):
            raise NotImplementedError(f"inject={self.inject!r} is not written yet")

        else:
            raise ValueError(f"inject={self.inject!r} does not match: 'witness' needs set_driver_laser(), "
                             "'driver' must not have a laser")

        self.zmax = z_driver + 0.5 * self.lambda_p                  # the window follows the driver
        self.zmin = self.zmax - self.window_length
        return z_start

    def set_driver_laser(self, a0 = 1.713, w0 = 30e-6, ctau = 5.86e-6, lambda0 = 0.8e-6, zf=None):
        self._check_not_built()
        self.a0 = a0
        self.w0 = w0
        self.ctau = ctau
        self.lambda0 = lambda0
        self.zf = zf

        zf_text = "plateau middle" if zf is None else f"{zf*1e3:g} mm"
        print(f"Driver laser: a0 = {a0}, w0 = {w0*1e6:g} um, ctau = {ctau*1e6:g} um, lambda0 = {lambda0*1e6:g} um, zf = {zf_text}")
        
    def _laser_zf(self):
        """z of the laser focus [m]: zf if given, else the middle of the plateau."""
        if self.zf is not None:
            return self.zf
        up, down = self.ramp
        plateau = self.total_propagation - up - down
        return self.p_zmin + up + 0.5 * plateau

    def _laser_grid(self):
        """
        Replace the grid by the one the laser needs: dz = lambda0/24, dt = dz/c
        (so Nz follows from the window length and the Nz given to
        set_Moving_Window is not used), dr = 0.6 um, and rmax large enough for
        the laser spot where it starts (it is wider than w0 when the focus is far).
        """
        z_laser = self.z_laser
        z_rayleigh = np.pi * self.w0**2 / self.lambda0
        w_launch = self.w0 * np.sqrt(1 + ((z_laser - self._laser_zf()) / z_rayleigh)**2)
        self.rmax = max(1.5 * self.lambda_p, 3 * self.w0, 2 * w_launch)
        self.Nz = int(round(self.window_length / (self.lambda0 / 24)))
        self.dz = self.window_length / self.Nz
        self.dt = self.dz / c
        self.Nr = int(round(self.rmax / 0.6e-6))
        self.dr = self.rmax / self.Nr
        self.p_rmax = self.rmax   # the plasma fills the whole radial extent
        print(f"Laser grid: dz = {self.dz*1e9:.1f} nm, Nz = {self.Nz}, dr = {self.dr*1e6:.2f} um, Nr = {self.Nr}, "
              f"rmax = {self.rmax*1e6:.0f} um (launch spot w = {w_launch*1e6:.0f} um)")
        self.set_sim_length(self.total_propagation)   # dt changed: update N_steps
        if 3 * self.ctau > 0.5 * self.lambda_p:
            warnings.warn("The laser pulse (3 c*tau) does not fit in the window ahead of it")

    def _add_laser(self):
        """Put the Gaussian laser pulse in the simulation (centre z_laser, focus zf)."""
        laser = GaussianLaser(a0=self.a0, waist=self.w0, tau=self.ctau / c, z0=self.z_laser,
                              zf=self._laser_zf(), lambda0=self.lambda0)
        add_laser_pulse(self.sim, laser)
        print(f"Laser added: centre at {self.z_laser*1e6:.1f} um, focus at {self._laser_zf()*1e3:.2f} mm")

    # --------------------
    # Beam parameters
    # --------------------
    def set_beam_charge(self, beam_charge):
        """
        Set the total beam charge.

        Parameters
        ----------
        beam_charge : float
            Total beam charge [pC].
        """
        self.total_charge = beam_charge  # in pC
        self.charge_set_by_user = True   # takes priority over the charge of the input bunch
        print(f"Beam charge: {self.total_charge} pC")

    # --------------------
    # Initialize simulation
    # --------------------
    def initialise_plasma(self):
        """
        Initialise the FBPIC simulation and add plasma species.

        Creates the FBPIC Simulation object and adds background
        electron and proton (ion) species filling the plasma volume.
        Must be called after all simulation parameters are set.
        """
        print("Initializing simulation(1)...")
        self.sim = Simulation(self.Nz, self.zmax, self.Nr, self.rmax, self.Nm, self.dt, zmin=self.zmin,
                              n_order=self.n_order, use_cuda=self.use_cuda,
                              boundaries={'z': 'open', 'r': 'reflective'}, )

        dens_func = self._dens_func   # always given: FBPIC then respects p_zmin even outside the window

        self.electrons = self.sim.add_new_species(
            q=-e, m=m_e, n=self.n0,
            dens_func=dens_func,
            p_zmin=self.p_zmin,  # Start where plasma actually exists
            p_zmax=self.p_zmax,
            p_rmax=self.p_rmax,
            p_nz=self.p_nz, p_nr=self.p_nr, p_nt=self.p_nt
        )

        # Plasma ions
        self.protons = self.sim.add_new_species(
            q=e, m=m_p, n=self.n0,
            dens_func=dens_func,
            p_zmin=self.p_zmin,  # Match electrons
            p_zmax=self.p_zmax,
            p_rmax=self.p_rmax,
            p_nz=self.p_nz, p_nr=self.p_nr, p_nt=self.p_nt
        )


    def set_input_Gaussian(self, sigma_z =1.4e-5, sigma_r =1.85e-5, n_emit=4.426719e-6, sig_gamma=6.05, n_macroparticles=262144, injection_plane=None, energy_MeV=250):

        """
        Inject a Gaussian witness beam into the simulation.

        Parameters
        ----------
        sigma_z : float, optional
            Longitudinal RMS bunch length [m]. Default is 1.4e-5.
        sigma_r : float, optional
            Transverse RMS beam size [m]. Default is 1.85e-5.
        n_emit : float, optional
            Normalised transverse emittance [m·rad]. Default is 4.426719e-6.
        sig_gamma : float, optional
            RMS energy spread in units of gamma. Default is 6.05.
        n_macroparticles : int, optional
            Number of macro-particles. Default is 262144.
        injection_plane : float, optional
            z position of the injection plane in units of lambda_p.
            Default is None: the plasma entrance (p_zmin).
        energy_MeV : float, optional
            Mean beam energy [MeV]. Default is 250.
        """

        self.gamma_b = energy_MeV / 0.511  # gamma = E [MeV] / (m_e c^2 = 0.511 MeV)
        # Make beam much more compact: ~10 µm instead of ~84 µm
        self.beam_sigma_z = sigma_z  # Longitudinal RMS size ~8 µm
        self.beam_sigma_r = sigma_r  # Transverse RMS size ~8 µm
        self.beam_z0 = self.set_layout(sigma_z)   # also places the window
        self.n_particles = n_macroparticles

        self._build()
        self.beam = add_particle_bunch_gaussian(
                self.sim, q=-e, m=m_e, gamma0=self.gamma_b,
                n_emit=n_emit,  # Zero emittance (idealized beam)
                sig_r=self.beam_sigma_r, sig_z=self.beam_sigma_z, sig_gamma=sig_gamma,
                n_physical_particles= self.total_charge*1e-12/e,
                n_macroparticles= n_macroparticles,
                tf=0,  # Injection time
                zf=self.beam_z0,  # Beam center position
                z_injection_plane= self.p_zmin if injection_plane is None else injection_plane * self.lambda_p,
                boost=None,)
        print(f"Simulation Build")
        print(f"Number of MacroParticle: {self.n_particles} ")
        print(f"gamma: {self.gamma_b} ")
        print(f"Longitudinal RMS(sigma_z): {self.beam_sigma_z*1e6} µm")
        print(f"Transverse RMS(sigma_r): {self.beam_sigma_r*1e6} µm")
        print(f"normalised emittance: {n_emit*1e6}µm*mrad")

    def set_input_dict(self, input):
        """
        Inject a beam from a dictionary of particle arrays.

        Reads particle positions and momenta from a dictionary, shifts
        the bunch along z to the position given by inject (see set_layout),
        and adds the beam species to the simulation. The shift is added
        back to z in get_output_h5.

        Parameters
        ----------
        input : dict
            Dictionary with keys 'x', 'y', 'z', 'px', 'py', 'p',
            each containing a numpy array of particle coordinates
            or momenta. Positions in [m], momenta as βγ.
        """
        for k, v in input.items():
            if k == "x":
                self.x_beam = np.array(v)
            if k == "y":
                self.y_beam = np.array(v)
            if k == "z":
                self.z_beam = np.array(v)
            if k == "px":
                self.px_beam = np.array(v)
            if k == "py":
                self.py_beam = np.array(v)
            if k == "p":
                self.pz_beam = np.array(v)
        self.n_particles = len(self.x_beam)
        # charge carried by the input bunch [C], unless set_beam_charge() was called
        if input.get("charge") is not None and not self.charge_set_by_user:
            self.total_charge = abs(input["charge"]) * 1e12  # C -> pC
        print(f"Beam charge used: {self.total_charge:.2f} pC")
        print(f"The max logitonial velocity {np.max(self.pz_beam)}")
        print(f"  Loaded {self.n_particles} particles from file")

        # Apply z-offset to beam positions
        sigma_z = np.std(self.z_beam)
        z_start = self.set_layout(sigma_z)                    # also places the window
        self.beam_z0_off = np.mean(self.z_beam) - z_start     # added back in get_output_h5
        self.z_beam = self.z_beam - self.beam_z0_off
        print(f"  Applied z-offset: -{self.beam_z0_off} m")
        print(f"  New z_beam range: [{self.z_beam.min():.6f}, {self.z_beam.max():.6f}] m")

        # Add beam species to simulation
        self._build()
        outside = ((self.z_beam < self.zmin) | (self.z_beam > self.zmax)
                   | (np.hypot(self.x_beam, self.y_beam) > self.rmax))
        if outside.any():
            warnings.warn(f"{outside.sum()} of {self.n_particles} particles are outside the "
                          "simulation window and will be lost")
        ahead = self.z_beam > self.p_zmin
        if ahead.any():
            warnings.warn(f"{ahead.sum()} of {self.n_particles} particles start inside the plasma "
                          f"(z > {self.p_zmin*1e6:.0f} um)")

        # w: number of real electrons per macroparticle (a float: int() lost charge)
        self.w_beam = np.full(self.n_particles, self.total_charge*1e-12/(self.n_particles*e))
        print(f"weight = {self.w_beam[0]:.3f} electrons per macroparticle")
        self.beam = add_particle_bunch_from_arrays(self.sim, q=-e, m=m_e, x=self.x_beam,
                                                    y=self.y_beam, z=self.z_beam, ux=self.px_beam, 
                                                    uy =self.py_beam, uz=self.pz_beam, w=self.w_beam,
                                                    z_injection_plane = self.p_zmin)

    def set_input_sdds(self, sdds_dir):
        """
        Inject a beam from an Elegant SDDS output file.

        Converts the SDDS file to a particle dictionary using
        sdds2fbpic and passes it to set_input_dict().

        Parameters
        ----------
        sdds_dir : str
            Path to the Elegant output SDDS file.
        """
        f = pySSE.Converters.sdds2fbpic(sdds_dir)
        self.set_input_dict(f)

    def set_input_h5(self, input):
        """
        Inject a beam from an OpenPMD HDF5 file.

        Intended to receive the output of Elegant_runner.get_output()
        and pass it to set_input_dict().

        Parameters
        ----------
        input : dict
            Particle dictionary in the format returned by sdds2fbpic,
            with keys 'x', 'y', 'z', 'px', 'py', 'p'.
        """
        self.set_input_dict(input)

    def run(self, diag_period=None, fieldtype =["E", "rho"], extra_species = None):
        """
        Run the FBPIC simulation with diagnostics.

        Sets up field and particle diagnostics, then runs the simulation
        for N_steps time steps.

        Parameters
        ----------
        diag_period : int, optional
            Number of steps between diagnostic outputs; 0 saves only the final
            step. Default is None: use the value given to Fbpic_runner.
        fieldtype : list of str, optional
            Field components to save. Default is ['E', 'rho'].
        extra_species : dict, optional
            Additional particle species to include in diagnostics,
            as {name: species} pairs. Default is None.
        """
        if not hasattr(self, "beam"):
            raise RuntimeError("no bunch: call set_input_dict / set_input_sdds / set_input_Gaussian first")
        if diag_period is None:        # not given here: use the one from __init__
            diag_period = self.period
        if diag_period > 0:
            self.diag_period = diag_period
        else:
            self.diag_period = max(self.N_steps, 1)

        if self.betatron:
            # compute the synchrotron (betatron) radiation of the bunch at every step
            self.beam.activate_synchrotron(
                # 10 eV - 20 keV in J, 10 eV per bin. FBPIC ignores particles whose
                # critical energy is below 4 bins (40 eV)
                photon_energy_axis=(10 * e, 20e3 * e, 2000),
                theta_x_axis=(-40e-3, 40e-3, 80),             # +- 40 mrad
                theta_y_axis=(-40e-3, 40e-3, 80))

        species = {"electrons": self.electrons, "beam": self.beam}
        if extra_species is not None:
            species.update(extra_species)
        # --------------------
        # Diagnostics
        # -------------------
        def diagnostics(period, **limits):
            diags = [
                # Save only E-field components (not B-field)
                FieldDiagnostic(period, self.sim.fld, comm=self.sim.comm,
                    fieldtypes=fieldtype,  # Only E-field and charge density
                    write_dir=self.write_dir, **limits),
                # Save all particle species
                ParticleDiagnostic(period, species, comm=self.sim.comm,
                    write_dir=self.write_dir, **limits),
            ]
            if self.betatron:
                # own folder: the file names are the same as for the particles
                diags.append(SynchrotronRadiationDiagnostic(
                    period, species={"beam": self.beam}, comm=self.sim.comm,
                    write_dir=os.path.join(self.write_dir, "radiation"), **limits))
            return diags

        self.final_iteration = self.sim.iteration + self.N_steps
        self.sim.diags = diagnostics(self.diag_period)
        if self.final_iteration % self.diag_period != 0:
            # make sure the last step is written as well
            self.sim.diags += diagnostics(1, iteration_min=self.final_iteration,
                                          iteration_max=self.final_iteration + 1)
        # --------------------
        # Run simulation
        # --------------------
        print("Starting simulation...")
        print(f"diag_period: {self.diag_period} ")
        print(f"Field type: {fieldtype}")
        print(f"species: {species}")
        # errors are not caught: a failed run must not look like a successful one
        self.sim.step(self.N_steps+1)
        print("Simulation completed successfully!")

    def get_output_h5(self):
        """
        Read the final output HDF5 file and correct the z-offset.

        Opens the output HDF5 file from the last diagnostic step,
        restores the original z coordinates by reversing the offset
        applied in set_input_dict(), and returns the open file object.

        Returns
        -------
        h5py.File
            Output particle distribution in OpenPMD HDF5 format with
            z positions corrected back to the lab frame.
        """
        output = f"{self.write_dir}/hdf5/data{self.final_iteration:08d}.h5"
        data = h5py.File(output, "r+")
        iteration = list(data['data'].keys())[0]  # get last iteration
        for species in data[f'data/{iteration}/particles'].keys():
            path = f'data/{iteration}/particles/{species}/position/z'
            data[path][:] = data[path][:] + self.beam_z0_off
        return data


    def track(self, particles):
        """
        Run a full FBPIC tracking step in the S2E pipeline.

        Convenience method that calls set_input_h5(), run(), and
        get_output_h5() in sequence. This is the method called by
        the S2E pipeline.

        Parameters
        ----------
        particles : dict
            Input particle dictionary in the format returned by
            Elegant_runner.get_output(), with keys 'x', 'y', 'z',
            'px', 'py', 'p'.

        Returns
        -------
        h5py.File
            Output particle distribution in OpenPMD HDF5 format, ready
            to be passed to the next tracker in the pipeline.

        Examples
        --------
        # output = f.track(elegant_output)
        """
        self.set_input_h5(particles)
        self.run()
        output = self.get_output_h5()
        return output


