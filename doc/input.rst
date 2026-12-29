

The GIMIC input file
====================

The GIMIC input file is parsed by the ``getkw`` python parser, which
defines a grammar system based on sections and keywords in a recursive
manner. The input is in principle line oriented, but lines may be 
continued using a pipe symbol ``|`` at the end of a line. Furthermore, 
blanks and tabs are insignificant, with the exception of strings. 
Lines may be commented until end-of-line with a hash sign (#).

Sections are delimited by curly brackets ``section{...}``, and may have 
a keyword argument enclosed in parentheses ``section(argument){...}``.

Keywords come in two different types; simple keywords consisting of
integers, reals or strings (enclosed in double quote marks ``"string"``), 
and array keywords. Array keywords are enclosed in square brackets and the 
elements – integers, reals or strings – are delimited by a comma, e.g. 
``keyword = [0,1,2]``.

Keywords
--------

The top level section defines a few global parameters:

calc=cdens,integral
    This keyword determines what is to be calculated, and in what order.
    The possible options are: ’cdens’ – calculate current densities,
    ’integral’ – integrate the current flow through a cut-plane. Each of these options
    have their own respective sections to specify options and grids.

title
    Useless keyword, but since every program with a bit of self respect
    has a title, GIMIC also has one…

basis=MOL
    Name of the MOL file (eg. MOL or mol or whatever). A relative path can also be given.

density=XDENS
    Name of the density file (eg. XDENS). A relative path can also be given.

debug=1
    Set debug level. The higher the number, the more useless output one
    gets.

openshell=false
    Open-shell calculation
    
magnet=[Bx,By,Bz] 
    Define the direction of the external magnetic field by its vector 
    components

magnet\_axis=z
    Specify the magnetic field along a defined axis. Valid
    options are: i,j,k or x,y,z or X. “i,j,k” are the directions of the
    basis vectors defining the integration plane.
    “x,y,z” are the absolute fixed laboratory axis. 
    Note that ``magnet\_axis=X`` is used to specify the magnetic field 
    along the direction which is orthogonal to the molecular plane, but 
    parallel to the integration plane.

Grid section
-----------------

Grid types
~~~~~~~~~~~~
The currently implemented grids are

even
    The grid points are spaced uniformly 

base
    Uniformly distributed grid points in 2D or 3D. Used in current-density 
    calculations

bond
    Defining an integration plane passing through a particular chemical bond. 
    Used for the integration of the current strength. 

Custom grids can also be employed. 

Definition 
~~~~~~~~~~~~

A grid can be defined in the following manner:


Grid(type) {
  ...
}


Bond grid
~~~~~~~~~~~

The keywords specific to the **bond** type grid employed in the integration of the 
strength of the current density are:

bond=[a,b]
    Define the integration plane to cross the bond betweens atoms *a* and *b*. 
    The indices are chosen according to the MOL file (``coord`` file from Turbomole 
    calculations). Alternatively, two Cartesian coordinates can be employed via the 
    keywords ``coord1`` and ``coord2``.
    
coord1 = [x1,y1,z1]
    and
coord2 = [x2,y2,z2]
    Specify a pair of Cartesian coordinates instead of atomic indices. 
    The integration plane will cross the line between the two points. Alternatively, 
    use atomic indices using the keyword ``bond=[a,b]``.

fixpoint=c
    Specify an atomic index to use as the third point defining the integration plane. 
    Alternatively, specify an arbitrary point using the keyword ``fixcoord``.

fixcoord=[x, y, z]
    Specify an arbitrary point in 3D as the third point defining the integration plane.
    Alternatively, specify an atomic index using the keyword ``fixpoint``.
    
distance=r
    Define the distance between the two atoms or two Cartesian coordinates 
    between which the integration plane will cross. 
    
height=[-a, b]
    Specify the distance *a* between the bottom vertex of the integration plane 
    and the bond using the number *-a*. Specify the distance *b* between the top 
    vertex of the integration plane and the bond using the number *b*.
    
width=[-a,b]
    Specify the lengths *a* and *b* on both sides of the chemical bond.

type=gauss                  
    Use Gauss distribution of grid points for the Gauss quadrature
    
gauss_order=9               
    The order of the Gauss quadrature

Base grid
~~~~~~~~~~~~~~

The keywords for the **base** type grid employed in current-density calculations are:

origin=[x, y, z]
    This keyword specified the Cartesian cooridnate of the bottom left 
    corner of the plane or cube used during the current-density calculation. 

ivec=[x, y, z] 
    The direction of the vertical basis vector for the plane or cube.

jvec=[x, y, z] 
    The direction of the horizontal basis vector for the plane or cube. 
    The third vector specifying the cube is calculated as k = i × j, 
    therefore it is not given explicitly. 

length=[a, b, c] 
    The length of each side of the plane or cube. 

Universal keywords
~~~~~~~~~~~~~~~~~~~~

The following keywords are valid for both base and bond grids.

spacing=[a, b, c] 
    The distance between the grid points in the three directions (the basis 
    vectors i, j, and k). One should specify either ``spacing`` 
    or ``grid_points``.

grid_points=[a, b, c] 
    The specific number of grid points in each direction. One should specify either 
    ``spacing`` or ``grid_points``.

rotation=[a, b, c] 
    The angles of rotation in space.

rotation_origin=[x, y, z] 
    The point in space around which to rotate. If not specified, the rotation is 
    done at the middle of the bond.

Density decomposition section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The **DensityDecomposition** block defines the decomposition of the total density matrices **XDENS**
into user-defined groups of molecular orbitals and optionally performs the *cdens* calculation for each partial density.
The decomposed density matrices are located in the XDENSes folder in the corresponding subfolders.
To start calculation in addition to **XDENS** and **MOL**, file with MO coefficients in Cartesian AO basis produced
by tool **tm2aomix** from Turbomole package (``t2aomix`` in Turbomole 8; it asks two questions, which a batch job
can answer with empty lines: ``printf "\n\n\n" | t2aomix``).

cdens_calc=``on`` / ``off``
    When ``on``, a *cdens* run is launched inside each ``XDENSes/<group>/`` directory.

mofile="aomix.in"
    Path to the file containing MO coefficients in Cartesian AO basis produced by ``tm2aomix``,
    or to Turbomole's own ``mos`` file. GIMIC recognises a ``mos`` file by its first line
    (``$scfmo``) and transforms the orbitals from Turbomole's spherical functions to the
    Cartesian functions of **XDENS** itself, so that ``tm2aomix`` is not needed. This works
    for s to h functions, but only for calculations without point-group symmetry
    (``$symmetry c1``), because the ``mos`` file of a symmetric calculation holds
    symmetry-adapted functions.
    In such a calculation every orbital carries the label ``a``. The irreps
    needed for choosing the groups can be taken from a calculation of the same
    molecule with symmetry: the orbitals are numbered by energy in both, so
    the numbers carry over if the orbital energies of the two calculations
    agree. Orbitals of a degenerate level must stay together in one group,
    because without symmetry Turbomole returns an arbitrary mixture of them.

groups=$groups
       pi=[17, 20-21] # Grouped density pi orbitals of benzene
       sigma=[1-16, 18, 19] # sigma orbitals, core orbitals included
       $end

The decomposition is defined for closed-shell Hartree--Fock and Kohn--Sham
densities with s, p, d, f, g and h basis functions. Turbomole's AOMix export does
not write functions beyond g (it reports an error and leaves no file), so
basis sets with h functions need the ``mos`` file as ``mofile``. The run stops
with a message for ``openshell=true``, for basis functions beyond g in a file of
``tm2aomix`` or beyond h in a ``mos`` file, and when **XDENS** is not
the density of doubly occupied orbitals of the ``mofile`` (for example a
correlated density, or files from two different calculations).

**Which groups have a strength that does not depend on the integration plane.**
The current density of a single orbital, or of a group of orbitals, is in
general not divergence free, so its strength depends on where the integration
plane is placed. The magnetic field mixes the occupied orbitals with each
other, and in the decomposition every pair of occupied orbitals shares its
mixing term equally. The current of a group is free of sources from this term
only if the group is *closed*: no orbital of the group is mixed by the field
with an occupied orbital outside the group. Which orbitals mix follows from
symmetry: an orbital of irreducible representation :math:`\Gamma` mixes with
the occupied orbitals of :math:`\Gamma \otimes \Gamma(R)`, where
:math:`\Gamma(R)` is the representation of the rotation about the field
direction.

* In a planar molecule in a perpendicular field the set of all sigma orbitals
  and the set of all pi orbitals are closed.
* Core and valence orbitals of the same symmetry are not closed. For benzene
  (B3LYP/def2-TZVP) the strength of the six core orbitals alone is between 7.5
  and 0.1 nA/T for integration planes rotated by 0 to 30 degrees about the
  ring axis, and the valence sigma orbitals show the opposite change. Keep the
  core orbitals in the sigma group, as in the example above.
* A single orbital is in general not closed, even when it is the only occupied
  orbital of its irreducible representation, and neither is one member of a
  degenerate pair.

For groups that are not closed the strength has to be averaged over the
position of the plane with ``calc=scangrid``, and the average depends on the
rotation axis and on the range of angles.

ScanGrid section
~~~~~~~~~~~~~~~~

If the **ScanGrid** section is in the input file and ``calc=scangrid`` is specified at the top, GIMIC will perform a
series of calculations at different integration plane positions, defined by specific keywords.
Currently, only rotation of the integration plane (``ScanGrid(rotation)``) is supported.
The rotation is performed around a vector defined by ``rotation_origin`` and ``rotation_axis``.

XDENS files are expected **only** in subdirectories inside the folder defined by ``xdenses_path``. Exactly two out of the
three parameters ``max_angle``, ``step``, and ``nsteps`` must be specified. Optionally, scanning can also be performed
on the total (non-decomposed) densities via ``add_total_to_scan``.

After the scan, average values per group are printed to stdout, and *_scan.dat files are generated containing current
dependencies (dia, para, total).

Because the contribution of orbitals to the magnetically induced ring current in general depends on the orientation
of the integration plane (see the previous section for the groups for which it does not), spatial averaging via
rotation is needed. Thus, ``ScanGrid`` calculations combined with density decomposition are required for evaluating
orbital contributions to the MIRC strength of such groups.

The scan turns the integration plane of the ``Grid`` section about the Cartesian axis ``rotation_axis`` through
``rotation_origin``, starting from the plane as it is defined there, including a ``rotation`` given in the ``Grid``
section. The angles run from 0 in steps of ``step``; with ``step`` and ``max_angle`` the last angle is the largest
multiple of ``step`` that does not exceed ``max_angle``. Giving all three of ``max_angle``, ``step`` and ``nsteps``
is an error.

max_angle
    Maximal angle of rotation in degrees.

step
    Rotation step in degrees.

nsteps
    Number of steps

rotation_origin=[0.0, 0.0, 0.0]
    Rotation vector origin

rotation_axis='Z'
    Rotation axis: 'X', 'Y' or 'Z'.

xdenses_path="XDENSes"
    Path to XDENS folders (must exist, even if empty)

add_total_to_scan=on
    include total XDENS in scan

Advanced section
-----------------

The keywords are given in the section:

Advanced {
   ...
}

The available keywords are:

lip_order=5
    Polynomial order of the Lagrange Interpolation Polynomials.
    If a calculation has been preformed on a even spaced grid, generate a
    grid suitable for Gaussian integration by doing Lagrange interpolation


spherical=off
    Use spherical cartesians (i.e. 5d/7f/10g…). This is usually handled
    automagically. Experts only.

diamag=on
    Turn on/off diamagnetic contributions (experts only)

paramag=on
    Turn on/off paramagnetic contributions (experts only)

GIAO=on
    Turn on/off gauge including atomic orbtitals (experts only)

screening=on
    Use screening to speed up calculations

screen\_thrs=1.d-8
    Screening threshold

Section: Essential
----------------------

The section contains some more specific keywords. 

ACID calculations
~~~~~~~~~~~~~~~~~~~~
ACID calculations can be defined by setting the calculation type to 
``calc=cdens`` and the grid to type base: ``Grid(base) {...}``

acid=on
    Turn on/off ACID calculation. It can only be done in current-density 
    calculations with the ``calc=cdens`` keyword and the respective grid. 

Modulus of the current density
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Calculate the mod(J) integral, this is useful to verify that the actual
integration grid is sensible in “tricky” molecules.

jmod=off
    Unless necessary, it should be turned off to save computational time.

Current-density calculations
------------------------------

Current density calculations are specified using the keyword ``calc = cdens``. 

ACID calculations can be performed in the current-density cal

acid=on
    Turn on/off ACID calculation

The produced files can be visualised in ParaView:

* ``acid.vti``: contains information about ACID function as VTK file compatible with ParaView
* ``jvec.vti``: contains information about the current density vector function as VTK file compatible with ParaView
* ``jmod.vti``: contains the signed modulus of the current density vector function and can be visualized via two isosurfaces in ParaView

Calculate the mod(J) integral, this is useful to verify that the actual
integration grid is sensible in “tricky” molecules.

Integration of the current strength
-------------------------------------
The calculation type has to be set to ``calc=integral`` and the grid to type bond. 
``Grid(bond) {...}``


