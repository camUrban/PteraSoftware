# Axes, Points, and Frames

In simulating flapping-wing dynamics and aerodynamics, Ptera Software uses several vector-valued quantities. To avoid ambiguity, these vectors often require additional details about their interpretation, such as axis systems, reference points, and reference frames. While generally simpler to denote, some scalar quantities can also require additional details to avoid ambiguity.

This document lays out Ptera Software's notation for defining vectors and scalars using these constructs. The notation and terminology I use is an extended version of that introduced in "Flight Vehicle Aerodynamics" by Mark Drela.

## Axis Systems vs. Reference Points vs. Reference Frames

An axis system, also called "axes," contains information about three directions. In Ptera Software, all axes are Cartesian, meaning their three basis directions are linear, not angular.

Reference points, also called "points," contain information about the location of a particular point in space.

Lastly, a reference frame, also called a "frame," contains information about the location of an "observer," and their motion relative to what is observed.

Consider the arbitrary vector **r**, which exists in 3D space. For now, let's say that **r** is a force vector. In order to express **r** using components (x, y, z), we must, at a minimum, pick an axis system. If instead **r** is a position vector, we need both axes and a reference point to serve as an origin, so we must pick both before writing down **r**'s three components. The same is true if **r** is a moment, but now the reference point no longer serves as an origin, but instead the point about which the moment acts. Lastly, if **r** is some time derivative of position, such as a velocity or acceleration vector, then we no longer need a reference point, but we do require both an axis system and a reference frame. Finally, some scalar quantities, such as speed, also depend on an observer's reference frame.

It is worth being precise about what a moment's reference point does and does not mean when the moment is transformed. Because the reference point is the point the moment acts about, and not an origin, expressing the same moment in a different axis system is a pure rotation of its components, exactly like a force or a velocity. The reference point only records which moment it is, and has no bearing on the rotation. Changing a moment's reference point is a separate, physical operation that requires its own formula rather than a coordinate transformation. A moment is therefore never re-referenced by a transformation's translation. A homogeneous transform only ever rotates it, the same way it rotates a force or a velocity (in code, this is `is_position` set to `False`. See [Angle Vectors and Transformations](ANGLE_VECTORS_AND_TRANSFORMATIONS.md)).

Due to the nested structure of Ptera Software's geometry objects, in practice, many vector-valued quantities like positions and moments, use reference points and axes that are defined locally within a given object. For information on how axes are defined relative to one another, and how vectors can be transformed within an axis system, read through [Angle Vectors and Transformations](ANGLE_VECTORS_AND_TRANSFORMATIONS.md).

## Specifying Axes, Points, and Frames

Given the varied requirements for vector-valued quantities, it is important that we are very specific when assigning them variable names or referencing them in text. Also, due to the hierarchical structure of Ptera Software's objects, additional specificity may be required depending on the context. For example, if we use a force vector within the `Wing` class that references wing axes, we still need to specify that this vector is given in wind axes, but we don't (and can't) specify which of the parent `Airplane`'s `Wing`'s axes we mean. In contrast, if we declare a variable inside the `Wing` class that references wing cross section axes, we must specify which of the `Wing`'s `WingCrossSection`s' axes we are referring to.

## Patterns

There are four useful combinations of axes, points, and frames. For variables that fall into each of these four cases, we denote them by appending information to their variable names using **IDs**. When referencing the variables in comments and docstrings, we add this additional information parenthetically using **names**:

1. Axes without a point and without a frame

   `[variable name]_[axes ID]`

   "[variable name] (in [axes name])"

2. Axes without a point and with a frame

   `[variable name]_[axes ID]__[frame ID]`

   "[variable name] (in [axes name], observed from the [frame name])"

3. Axes with a point and without a frame

   `[variable name]_[axes ID]_[point ID]`

   "[variable name] (in [axes name], relative to the [point name])"

4. Only a frame (for scalar values like speed)

   `[variable name]__[frame ID]`

   "[variable name] (observed from the [frame name])"

The correct name and ID for a particular axis system, point, or frame depends on the level of context. However, in all cases IDs consist of a series of abbreviations, moving in scope from most specific to least specific. By contrast, names move from least specific to most specific. Also, in contrast with IDs, the exact syntax for names is slightly flexible to allow for the description to sound correct in plain English.

Some variables hold only one scalar component of a vector-valued quantity, or a stack of one component. To name them, append the component letter (X, Y, or Z) to the end of the camelCase portion of the variable name, before any units marker, and keep the ID suffixes unchanged. Match the name's plurality to what the variable holds: a single component value singularizes the name, while a stack of component values keeps it plural. For example, `omegaXRad_BP1__E` holds only the x component of the angular velocity vector `omegasRad_BP1__E`. The same convention applies to angle vectors and their component time derivatives, as described in [Angle Vectors and Transformations](ANGLE_VECTORS_AND_TRANSFORMATIONS.md).

Some variables hold collections of a vector-valued quantity, which three camelCase prefixes denote. The stack prefix denotes an ndarray whose rows each hold one instance of the named quantity (e.g., `stackSlep_GP1_CgP1` holds one strip leading edge point per row). The grid prefix denotes an ndarray whose instances are arranged over two leading dimensions instead of one (e.g., `gridInterpolatedPoints_A_a` holds an (M, N, 3) arrangement of interpolated points). The list prefix denotes a Python list or tuple whose elements each hold one instance of the named quantity or collection (e.g., `listStackBrwrvp_GP1_CgP1` holds one stack per time step). The list prefix is a broad collection marker that does not encode nesting depth: a variable with multiple list levels still takes a single list prefix, with its indexing documented where it is defined (e.g., `listDeformationAnglesYRad_Wcsp_to_Wcs_ixyz` is indexed first by `Wing` and then by entry).

When a variable holds the position of a named point, its camelCase portion is the point's ID with the capitalization given in the list below, even though this makes an unprefixed variable name start with a capital letter (e.g., `Cg_GP1_CgP1` and `Slep_GP1_CgP1`). Collection prefixes and descriptive qualifiers (words like this, new, or last) keep their normal lowercase camelCase start, with the point ID capitalized inside (e.g., `thisCg_GP1_CgP1` and `stackSlep_GP1_CgP1`).

The standard abbreviations and names are given below for reference. See the section for a particular axis system, point, or frame for examples of the correct IDs and names in various contexts.

## ID Abbreviations and Names

* E: Earth
* B: body
* P: airplane
* W: wind
* Pr: problem
* G: geometry
* Gs: geometry axes (after accounting for symmetry)
* Wn: wing
* Wcs...: wing cross section
    * ...i: inner
    * ...o: outer
* Wcsp: wing cross section parent
* A...: airfoil
    * ...i: inner
    * ...o: outer
* D: diagram
* Eo: Earth origin
* Cg: center of gravity (CG)
* Cgs: CG (after accounting for symmetry)
* Ler: leading edge root point
* Lp: leading point
* Lpp: leading point parent
* Slep: strip leading edge point
* Do: diagram origin
* ...pp...: panel point
    * Fr...: front right
    * Fo...: forward outer
    * Fl...: front left
    * Fi...: forward inner
    * Bl...: back left
    * Bi...: backward inner
    * Br...: back right
    * Bo...: backward outer
    * C...: collocation
    * ...r[m]c[n]: (m, n)
* ...hvp...: horseshoe vortex point
    * Fr...: front right
    * Fl...: front left
    * Bl...: back left
    * Br...: back right
    * ...b...: bound
    * ...w...: wake
    * ...r[m]c[n]: (m, n)
    * ...[n]: n
* ...rvp...: ring vortex point
    * Fr...: front right
    * Fl...: front left
    * Bl...: back left
    * Br...: back right
    * C...: centroid
    * ...b...: bound
    * ...w...: wake
    * ...r[m]c[n]: (m, n)
* ...lvp...: line vortex point
    * S...: start
    * E...: end
    * C...: center
    * ...f: front leg
    * ...l: left leg
    * ...b: back leg
    * ...r: right leg

## Axis Systems

### 1. The Earth axis system

* Basis directions
    1. +x: North
    2. +y: East
    3. +z: Down
* Right-handed
* Ownership: None
* References
    * Text: ...in Earth axes...
    * Variables: `..._E...`

### 2. Body axes

* Source: Body axes follow Section 2.3 of "Aircraft Control and Simulation" by Stevens, Lewis, and Johnson (2016, third edition).
* Basis directions
    1. +x: Towards the front of the `Airplane`
    2. +y: Towards the right of the `Airplane`
    3. +z: Towards the bottom of the `Airplane`
* Right-handed
* Ownership: `Airplane`
* Local reference examples
    * Text: ...in body axes...
    * Variables: `..._B...`
* Non-local reference examples
    * Text: ...in the first Airplane's body axes...
    * Variables: `..._BP1...`

### 3. Wind axes

* Caveat: We assume a still airmass, so the freestream velocity observed from the body frame is solely due to the `Airplane`'s velocity observed from the Earth frame.
* Source: Wind axes, the angle of attack, and the angle of sideslip follow Section 2.3 of "Aircraft Control and Simulation" by Stevens, Lewis, and Johnson (2016, third edition).
* Basis directions
    1. +x: In line with (parallel, not anti-parallel, to) `Airplane`'s velocity observed from the Earth frame
    2. +y: In the direction perpendicular to first and third components\*
    3. +z: In the direction perpendicular to first and second components\*
* \*There are infinite options for the second and third components that satisfy the perpendicularity requirement. Therefore, we define them using a thought experiment: Imagine three unit vectors pointing along the body axes' basis directions. We perform a z-y extrinsic series (or, equivalently, a y-z' intrinsic series) of rotations through two angles, which we'll call beta and -alpha (note the negative sign), to construct wind axes from body axes. Read as an active rotation, this rotates the three unit vectors about the body y axis through -alpha first, and then about the resulting z axis through beta. For alpha in (-180.0, 180.0] and beta in [-90.0, 90.0], there is exactly one pair of angles that exactly aligns the x axis with the `Airplane`'s velocity observed from the Earth frame, with one exception: when |beta| = 90.0, the velocity lies along the body y axis, every alpha aligns the x axis with it, and alpha only rolls the y and z axes about the x axis, so we define alpha to be 0.0 there. Zero speed is a separate case: when the `Airplane`'s speed observed from the Earth frame is 0.0, there is no velocity to align the x axis with, so we define both alpha and beta to be 0.0 there, which makes wind axes coincide with body axes. This series of rotations also constructs the wind axes' +y and +z basis directions.
  The two angles alpha and beta are known as the angle of attack and the angle of sideslip. Equivalently, beta is the angle from the body xz plane to the `Airplane`'s velocity, and alpha is the angle from the body x axis to the velocity's projection onto the body xz plane. Wind axes are commonly defined using these angles. This is because they are intuitively understood by many aerodynamicists: for small |alpha| and |beta|, a positive alpha corresponds to the `Airplane`'s nose pointing above its direction of travel (relative wind coming from below the aircraft), and a positive beta to its nose pointing to the left of its direction of travel (relative wind coming from the right of the aircraft), where the wind axes' +z and +y basis directions define below and right. However, this can seem a bit cyclical, and it obscures some subtlety in their definition: rotating through -alpha before beta keeps the wind axes' +z basis direction in the body xz plane for every pair of angles, which allows us to define lift as the aerodynamic force's component in the wind axes' -z basis direction, thereby making lift independent of sideslip.
* Alternative way to think about basis directions (for small |alpha| and |beta|):
    1. +x: Approximately towards the front of the `Airplane`
    2. +y: Approximately towards the right of the `Airplane`
    3. +z: Approximately towards the bottom of the `Airplane`
* Right-handed
* Ownership: `SteadyProblem` or `UnsteadyProblem`
* Local reference examples
    * Text: ...in wind axes...
    * Variables: `..._W...`
* Non-local reference examples
    * Text: ...in the first Problem's wind axes...
    * Variables: `..._WPr1...`
* Named load components and coefficients
    * Induced drag and induced drag coefficient: The aerodynamic force component in the wind axes' -x basis direction. It is the negative of the wind axes' x force component (`-fX_W`) or force coefficient (`-cFX_W`), denoted in code by `inducedDrag_W` and `inducedDragCoefficient_W`.
    * Crosswind force and crosswind force coefficient: The aerodynamic force component in the wind axes' -y basis direction. It is the negative of the wind axes' y force component (`-fY_W`) or force coefficient (`-cFY_W`), denoted in code by `crosswindForce_W` and `crosswindForceCoefficient_W`.
    * Lift and lift coefficient: The aerodynamic force component in the wind axes' -z basis direction. It is the negative of the wind axes' z force component (`-fZ_W`) or force coefficient (`-cFZ_W`), denoted in code by `lift_W` and `liftCoefficient_W`.
    * Rolling moment and rolling moment coefficient: The aerodynamic moment component about the wind axes' +x basis direction, relative to the CG. It equals the wind axes' x moment component (`mX_W_Cg`) or moment coefficient (`cMX_W_Cg`), denoted in code by `rollingMoment_W_Cg` and `rollingMomentCoefficient_W_Cg`.
    * Pitching moment and pitching moment coefficient: The aerodynamic moment component about the wind axes' +y basis direction, relative to the CG. It equals the wind axes' y moment component (`mY_W_Cg`) or moment coefficient (`cMY_W_Cg`), denoted in code by `pitchingMoment_W_Cg` and `pitchingMomentCoefficient_W_Cg`.
    * Yawing moment and yawing moment coefficient: The aerodynamic moment component about the wind axes' +z basis direction, relative to the CG. It equals the wind axes' z moment component (`mZ_W_Cg`) or moment coefficient (`cMZ_W_Cg`), denoted in code by `yawingMoment_W_Cg` and `yawingMomentCoefficient_W_Cg`.

### 4. Geometry axes

* Source: Geometry axes follow Section 6.1 of "Flight Vehicle Aerodynamics" by Mark Drela (2014).
* Basis directions
    1. +x: Towards the back of the `Airplane` (aft)
    2. +y: Towards the right of the `Airplane`
    3. +z: Towards the top of the `Airplane`
* Right-handed
* Ownership: `Airplane`
* Local reference examples
    * Text: ...in geometry axes...
    * Variables: `..._G...`
* Non-local reference examples
    * Text: ...in the first Airplane's geometry axes...
    * Variables: `..._GP1...`

### 5. Geometry axes (after accounting for symmetry)

* Basis directions: For a given `Wing`, the basis directions are identical to that `Wing`'s `Airplane`'s geometry axes if the `Wing` is non-symmetric or symmetric-continuous. For mirror-only `Wing`s, the basis directions are that `Wing`'s `Airplane`'s geometry axes reflected about that `Wing`'s symmetry plane.
* Right-handed for non-symmetric and symmetric-continuous `Wing`s. Left-handed for mirror-only `Wing`s.
* Ownership: `Wing`
* Local reference examples
    * Text: ...in geometry axes (after accounting for symmetry)...
    * Variables: `..._Gs...`
* Airplane-local reference examples
    * Text: ...in geometry axes (after accounting for the first Wing's symmetry)...
    * Variables: `..._Gs1...`
* Non-local reference examples
    * Text: ...in the first Airplane's geometry axes (after accounting for its second Wing's symmetry)...
    * Variables: `..._Gs2P1...`

### 6. Wing axes

* Basis directions
    1. +x: Towards the back of the `Wing` at its root
    2. +y: From a `Wing`'s root towards its second `WingCrossSection`'s plane
    3. +z: Towards the top surface of the `Wing`
* Right-handed for non-symmetric and symmetric-continuous `Wing`s. Left-handed for mirror-only `Wing`s.
* Ownership: `Wing`
* Local reference examples
    * Text: ...in wing axes...
    * Variables: `..._Wn...`
* Airplane-local reference examples
    * Text: ...in the first Wing's axes...
    * Variables: `..._Wn1...`
* Non-local reference examples
    * Text: ...in the first Airplane's second Wing's axes...
    * Variables: `..._Wn2P1...`

### 7. Wing cross section axes

* Basis directions
    1. +x: Towards the trailing edge in the `WingCrossSection`'s plane
    2. +y: Normal to the `WingCrossSection`'s plane in the direction of the next `WingCrossSection`
    3. +z: Towards the top surface of the `Wing`
* Right-handed for `WingCrossSection`s of non-symmetric and symmetric-continuous `Wing`s. Left-handed for `WingCrossSection`s of mirror-only `Wing`s.
* Ownership: `WingCrossSection`
* Local reference examples
    * Text: ...in wing cross section axes...
    * Variables: `..._Wcs...`
* Wing-local reference examples
    * Text: ...in the first WingCrossSection's axes...
    * Variables: `..._Wcs1...`
* Airplane-local reference examples
    * Text: ...in the second Wing's third WingCrossSection's axes...
    * Variables: `..._Wcs3Wn2...`
* Non-local reference examples
    * Text: ...in the first Airplane's second Wing's first WingCrossSection's axes...
    * Variables: `..._Wcs1Wn2P1...`

### 8. Wing cross section parent axes

* Basis directions: Identical to Wing axes for a `Wing`'s first `WingCrossSection`, and identical to the previous `WingCrossSection`'s axes for subsequent ones.
* Right-handed for `WingCrossSection`s of non-symmetric and symmetric-continuous `Wing`s. Left-handed for `WingCrossSection`s of mirror-only `Wing`s.
* Ownership: `WingCrossSection`
* Local reference examples
    * Text: ...in wing cross section parent axes...
    * Variables: `..._Wcsp...`
* Wing-local reference examples
    * Text: ...in the first WingCrossSection's parent axes...
    * Variables: `..._Wcsp1...`
* Airplane-local reference examples
    * Text: ...in the second Wing's third WingCrossSection's parent axes...
    * Variables: `..._Wcsp3Wn2...`
* Non-local reference examples
    * Text: ...in the first Airplane's second Wing's first WingCrossSection's parent axes...
    * Variables: `..._Wcsp1Wn2P1...`

### 9. Airfoil axes

* Basis directions
    1. +x: Chordwise towards the `Airfoil`'s trailing point
    2. +y: Normal to the chord towards the `Airfoil`'s upper line
* Two-dimensional
* Ownership: `Airfoil`
* Local reference examples
    * Text: ...in airfoil axes...
    * Variables: `..._A...`
* Wing-local reference examples
    * Text: ...in the second WingCrossSection's Airfoil's axes...
    * Variables: `..._AWcs2...`
* Airplane-local reference examples
    * Text: ...in the second Wing's third WingCrossSection's Airfoil's axes...
    * Variables: `..._AWcs3Wn2...`
* Non-local reference examples
    * Text: ...in the first Airplane's second Wing's first WingCrossSection's Airfoil's axes...
    * Variables: `..._AWcs1Wn2P1...`

### 10. Diagram axes

* Only relevant in the rendering code that draws diagrams and the scenes that `draw()` and `animate()` render
* Basis directions: Identical to the axes a diagram is drawn in. For example, a `Wing`'s diagram is drawn in geometry axes, and a `SteadyProblem`'s diagram is drawn in the first `Airplane`'s geometry axes. The scenes that `draw()` and `animate()` render are drawn in the first `Airplane`'s geometry axes, or in Earth axes for a free flight solver.
* Right-handed or left-handed, matching the axes the diagram is drawn in
* Ownership: None
* References
    * Text: ...in diagram axes...
    * Variables: `..._D...`

## Reference Points

### 1. Earth origin

* A fixed point serving as the global spatial origin
* Ownership: None
* References
    * Text: ...relative to the Earth origin...
    * Variables: `..._Eo`

### 2. CG

* Position of the `Airplane`'s CG
* Ownership: `Airplane`
* Local reference examples
    * Text: ...relative to the CG...
    * Variables: `..._Cg`
* Non-local reference examples
    * Text: ...relative to the first Airplane's CG...
    * Variables: `..._CgP1`

### 3. CG (after accounting for symmetry)

* For a non-symmetric or symmetric-continuous `Wing`, this is identical to its `Airplane`'s CG. For mirror-only `Wing`s, it is their `Airplane`'s CG reflected across that `Wing`'s symmetry plane.
* Ownership: `Wing`
* Local reference examples
    * Text: ...relative to the CG (after accounting for symmetry)...
    * Variables: `..._Cgs`
* Airplane-local reference examples
    * Text: ...relative to the CG (after accounting for the first Wing's symmetry)...
    * Variables: `..._Cgs1`
* Non-local reference examples
    * Text: ...relative to the first Airplane's CG (after accounting for its second Wing's symmetry)...
    * Variables: `..._Cgs2P1`

### 4. Leading edge root point

* Root point of the `Wing`'s leading edge
* Ownership: `Wing`
* Local reference examples
    * Text: ...relative to the leading edge root point...
    * Variables: `..._Ler`
* Airplane-local reference examples
    * Text: ...relative to the first Wing's leading edge root point...
    * Variables: `..._Ler1`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's leading edge root point...
    * Variables: `..._Ler2P1`

### 5. Leading point

* The leading point of the `WingCrossSection`
* Ownership: `WingCrossSection`
* Local reference examples
    * Text: ...relative to the leading point...
    * Variables: `..._Lp`
* Wing-local reference examples
    * Text: ...relative to the first WingCrossSection's leading point...
    * Variables: `..._Lp1`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's first WingCrossSection's leading point...
    * Variables: `..._Lp1Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's first WingCrossSection's leading point...
    * Variables: `..._Lp1Wn2P1`

### 6. Leading point parent

* For a `Wing`'s first `WingCrossSection`, this is the `Wing`'s leading edge root point. For subsequent `WingCrossSection`s, this is the previous `WingCrossSection`'s leading point.
* Ownership: `WingCrossSection`
* Local reference examples
    * Text: ...relative to the leading point parent...
    * Variables: `..._Lpp`
* Wing-local reference examples
    * Text: ...relative to the first WingCrossSection's leading point parent...
    * Variables: `..._Lpp1`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's first WingCrossSection's leading point parent...
    * Variables: `..._Lpp1Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's first WingCrossSection's leading point parent...
    * Variables: `..._Lpp1Wn2P1`

### 7. Panel points

* The front right, front left, back left, back right, and collocation points of a `Panel`
* Ownership: `Panel`
* Local reference examples
    * Text: ...relative to the panel front right point...
    * Variables: `..._Frpp`
* Wing-local reference examples
    * Text: ...relative to the (3, 2) Panel's front right point...
    * Variables: `..._Frppr3c2`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's (3, 2) Panel's front right point...
    * Variables: `..._Frppr3c2Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's (3, 2) Panel's front right point...
    * Variables: `..._Frppr3c2Wn2P1`

### 8. Bound horseshoe vortex points

* Only relevant in steady horseshoe vortex lattice method simulations
* The front right, front left, back left, and back right points of a bound horseshoe vortex
* Ownership: horseshoe vortex
* Local reference examples
    * Text: ...relative to the bound horseshoe vortex front right point...
    * Variables: `..._Frbhvp`
* Wing-local reference examples
    * Text: ...relative to the (3, 2) Panel's bound horseshoe vortex's front right point...
    * Variables: `..._Frbhvpr3c2`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's (3, 2) Panel's bound horseshoe vortex's front right point...
    * Variables: `..._Frbhvpr3c2Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's (3, 2) Panel's bound horseshoe vortex's front right point...
    * Variables: `..._Frbhvpr3c2Wn2P1`

### 9. Bound ring vortex points

* The front right, front left, back left, and back right points of a bound ring vortex
* Ownership: ring vortex
* Local reference examples
    * Text: ...relative to the bound ring vortex front right point...
    * Variables: `..._Frbrvp`
* Wing-local reference examples
    * Text: ...relative to the (3, 2) Panel's bound ring vortex's front right point...
    * Variables: `..._Frbrvpr3c2`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's (3, 2) Panel's bound ring vortex's front right point...
    * Variables: `..._Frbrvpr3c2Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's (3, 2) Panel's bound ring vortex's front right point...
    * Variables: `..._Frbrvpr3c2Wn2P1`

### 10. Wake horseshoe vortex points

* Only relevant in steady horseshoe and steady ring vortex lattice method simulations
* The front right, front left, back left, and back right points of a wake horseshoe vortex
* Ownership: horseshoe vortex
* Local reference examples
    * Text: ...relative to the wake horseshoe vortex front right point...
    * Variables: `..._Frwhvp`
* Wing-local reference examples
    * Text: ...relative to the third wake horseshoe vortex's front right point...
    * Variables: `..._Frwhvp3`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's third wake horseshoe vortex's front right point...
    * Variables: `..._Frwhvp3Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's third wake horseshoe vortex's front right point...
    * Variables: `..._Frwhvp3Wn2P1`

### 11. Wake ring vortex points

* Only relevant in unsteady ring vortex lattice method simulations
* The front right, front left, back left, and back right points of a wake ring vortex
* Ownership: ring vortex
* Local reference examples
    * Text: ...relative to the wake ring vortex front right point...
    * Variables: `..._Frwrvp`
* Wing-local reference examples
    * Text: ...relative to the (3, 2) wake ring vortex's front right point...
    * Variables: `..._Frwrvpr3c2`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's (3, 2) wake ring vortex's front right point...
    * Variables: `..._Frwrvpr3c2Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's (3, 2) wake ring vortex's front right point...
    * Variables: `..._Frwrvpr3c2Wn2P1`

### 12. Line vortex points

* The start, end, and center points of a line vortex
* Ownership: line vortex
* Local reference examples
    * Text: ...relative to the line vortex start point...
    * Variables: `..._Slvp`
* Parent-vortex-local reference examples
    * Text: ...relative to the bound horseshoe vortex's front line vortex's center point...
    * Variables: `..._Clvpf`
* Wing-local reference examples
    * Text: ...relative to the (3, 2) bound horseshoe vortex's front line vortex's center point...
    * Variables: `..._ClvpfBhvr3c2`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's (3, 2) bound horseshoe vortex's front line vortex's center point...
    * Variables: `..._ClvpfBhvr3c2Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's (3, 2) bound horseshoe vortex's front line vortex's center point...
    * Variables: `..._ClvpfBhvr3c2Wn2P1`

### 13. Strip leading edge point (SLEP)

* Only relevant in aeroelastic simulations
* The leading edge point of a spanwise strip's outboard bounding `WingCrossSection`, which is the same `WingCrossSection` that receives the strip's torsional deformation. Each non-root `WingCrossSection` defines one strip and therefore one SLEP. On the panel mesh, the SLEP is the outboard front point of the strip's first-chordwise-row panel: the front-right panel point on a root-to-tip grid, and the front-left panel point on a mirror-meshed (tip-to-root) grid. In stacked panel arrays, `_Slep` is used without a numeric index to implicitly mean "relative to the SLEP of the panel's own strip," rather than referring to a single named point.
* Ownership: `Wing`
* Local reference examples
    * Text: ...relative to the strip leading edge point...
    * Variables: `..._Slep`
* Wing-local reference examples
    * Text: ...relative to the third strip's leading edge point...
    * Variables: `..._Slep3`
* Airplane-local reference examples
    * Text: ...relative to the second Wing's third strip's leading edge point...
    * Variables: `..._Slep3Wn2`
* Non-local reference examples
    * Text: ...relative to the first Airplane's second Wing's third strip's leading edge point...
    * Variables: `..._Slep3Wn2P1`

### 14. Diagram origin

* Only relevant in the rendering code that draws diagrams and the scenes that `draw()` and `animate()` render
* The point a diagram is drawn relative to. For example, a `Wing`'s diagram is drawn relative to the CG, and a `SteadyProblem`'s diagram is drawn relative to the first `Airplane`'s CG. The scenes that `draw()` and `animate()` render are drawn relative to the first `Airplane`'s CG, or relative to the Earth origin for a free flight solver.
* Ownership: None
* References
    * Text: ...relative to the diagram origin...
    * Variables: `..._Do`

## Reference Frames

### 1. Earth reference frame

* Inertial
* Attached rigidly to the Earth
* Ownership: None
* References
    * Text: ...observed from the Earth frame...
    * Variables: `...__E`

### 2. Body reference frame

* Non-inertial
* Attached rigidly to the `Airplane`'s body
* Ownership: `Airplane`
* Local reference examples
    * Text: ...observed from the body frame...
    * Variables: `...__B`
* Non-local reference examples
    * Text: ...observed from the second Airplane's body frame...
    * Variables: `...__BP2`

### 3. Wing reference frame

* Non-inertial
* Attached rigidly to the root of a `Wing`'s leading edge
* Ownership: `Wing`
* Local reference examples
    * Text: ...observed from the wing frame...
    * Variables: `...__Wn`
* Airplane-local reference examples
    * Text: ...observed from the second Wing's frame...
    * Variables: `...__Wn2`
* Non-local reference examples
    * Text: ...observed from the fourth Airplane's second Wing's frame...
    * Variables: `...__Wn2P4`

### 4. Wing cross section reference frame

* Non-inertial
* Attached rigidly to the leading point of a `WingCrossSection`
* Ownership: `WingCrossSection`
* Local reference examples
    * Text: ...observed from the wing cross section frame...
    * Variables: `...__Wcs`
* Wing-local reference examples
    * Text: ...observed from the third WingCrossSection's frame...
    * Variables: `...__Wcs3`
* Airplane-local reference examples
    * Text: ...observed from the second Wing's third WingCrossSection's frame...
    * Variables: `...__Wcs3Wn2`
* Non-local reference examples
    * Text: ...observed from the fourth Airplane's second Wing's third WingCrossSection's frame...
    * Variables: `...__Wcs3Wn2P4`

### 5. Wing cross section parent reference frame

* Non-inertial
* Attached rigidly to the leading parent point of a `WingCrossSection`
* Ownership: `WingCrossSection`
* Local reference examples
    * Text: ...observed from the wing cross section parent frame...
    * Variables: `...__Wcsp`
* Wing-local reference examples
    * Text: ...observed from the third WingCrossSection's parent frame...
    * Variables: `...__Wcsp3`
* Airplane-local reference examples
    * Text: ...observed from the second Wing's third WingCrossSection's parent frame...
    * Variables: `...__Wcsp3Wn2`
* Non-local reference examples
    * Text: ...observed from the fourth Airplane's second Wing's third WingCrossSection's parent frame...
    * Variables: `...__Wcsp3Wn2P4`
