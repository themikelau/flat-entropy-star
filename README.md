## Getting the code
This code requires several modules from the publicly-available SPH code [Phantom](https://github.com/danieljprice/phantom). If you don't have Phantom, please download it following the instructions on its [Github repository](https://github.com/danieljprice/phantom). Set the environment variable `PHANTOM_DIR` to the path to your Phantom directory, e.g.:
```
export PHANTOM_DIR=/home/user/phantom
```
You may add this line to your .bashrc or .zshrc to avoid having to manually define this variable every time you wish to compile the code.

## Setting up your calculation
Before compiling the code, set up your calculation by editing the following part of `fixed_S_profile.f90`:
```
 !-----------------------------------------------------------------------------------------
 ! USER SETTINGS
 !-----------------------------------------------------------------------------------------
 !
 ! Choose total stellar mass (including core particle)
 Mstar = 12.0 * solarm
 !
 ! Choose number of zones
 N = 10000
 !
 ! Choose core mass
 mcore = 3.84048 * solarm
 !
 ! Choose core radius
 rcore = 18.5 * solarr
 !
 ! Choose desired stellar radius to shoot for
 Rstar = 4.3061478138863500e13
 !
 ! Desired surface pressure
 surfpres = 300.
 !
 ! Adjustment factor for shooting
 rhofac0 = 0.01   ! Multiplicative factor for adjusting central density
 Sfac = 0.008     ! Additive factor for adjusting entropy
 tol = 1d-3       ! Relative tolerance for matching surface pressure and radius to desired values
 !
 ! EoS options
 ieos = 12       ! only ieos=2,10,12,20 are supported
 irecomb = 0     ! only used for ieos = 20
 ientropy = 2    ! include both gas and radiation entropy, only used for do_ledoux = .false.
 gamma = 5./3.   ! adiabatic index, only used for ieos=2,12
 gmw = 0.61821   ! mean molecular weight, only used for ieos=12
 X_in = 0.687    ! hydrogen mass fraction (only used for ieos=10,20)
 Z_in = 0.0142   ! metallicity (only used for ieos=10,20)
 !-----------------------------------------------------------------------------------------
```
In a nutshell, specify the stellar mass, stellar radius, core mass, and core radius. The surface pressure specifies the outer boundary condition. You should also specify EoS-related options: `ieos` (equation of state type, following what Phantom uses), `ientropy` (see the `entropy` function in Phantom's `eos` module), `gamma` (adiabatic index), and `gmw` (mean molecular weight, assumed to be constant throughout star). So far, only ideal gas (`ieos=2`), MESA (`ieos=10`), ideal gas + radiation (`ieos=12`), and ideal gas + radiation + recombination (`ieos=20`) are supported (see their descriptions in Phantom documentation), and not all equations of state use all of the listed options.

You should also set sensible initial guesses for the central density and fixed value of specific entropy. If you are trying to set up a flat-entropy giant-star envelope, you could set `Sc` to be the specific entropy in a reference stellar model. Vary these values if the code struggles to converge onto a solution.
```
 !-----------------------------------------------------------------------------------------
 ! INITIAL GUESSES
 !-----------------------------------------------------------------------------------------
 !
 ! Central density
 rho(0) = 7.607091d-5
 !
 ! Central pressure
 pres(0) = 2.831573d10       ! Isn't actually used
 !
 ! Constant value of entropy
 Sc = 4569322041.73678
 !-----------------------------------------------------------------------------------------
```

## Compilation and execution
To compile the code, type
```
make flatSstar
```
Hopefully this is successful, and you should now have the executable `flatSstar`, which can be run by typing
```
./flatSstar
```
You must recompile every time you modify the settings in `fixed_S_profile.f90`.