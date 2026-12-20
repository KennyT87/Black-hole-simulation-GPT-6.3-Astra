# From the sky direction to the pixel

## 1. Units and the spacetime

The mass is 10⁶ solar masses. The code uses the nominal solar mass parameter 1.3271244 × 10²⁰ m³ s⁻² and c = 299792458 m/s. One length is GM/c² = 1,476,625.038 km and one time is GM/c³ = 4.925490948 s. Throughout the solver G = c = M = 1 and a = cJ/(GM²) = 0.95 numerically. A quoted radius is a Kerr coordinate radius. Multiplying it by GM/c² gives a coordinate scale in km, not a local circumference or a ruler distance.

Write μ = cos θ, B = r² + a², Σ = r² + a²μ², Δ = B − 2r and A = B² − a²Δsin²θ. In the source the last quantity is Observer::H. The sign convention is (−,+,+,+). The mass and spin are constant. The disk is a test medium with no backreaction.

The analytic outer horizon is r₊ = 1 + √(1 − a²). The outer static limit is 1 + √(1 − a²μ²). The region between them is the ergosphere. No worldline with constant position relative to infinity can remain timelike there. The visible shadow boundary is determined by photon trajectories and the observer. It need not appear centered on the horizon.

The equatorial circular photon radii are 2[1 + cos((2/3) arccos(∓a))]. Kerr also admits inclined spherical photon orbits. The renderer does not draw circles at these radii. Its higher-order images arise from the integrated rays. kerr.h computes the ISCO using the usual Z₁, Z₂ expression. checks.cpp separately brackets the outer horizon, two equatorial photon radii and the prograde stability boundary using Δ = 0, r² − 3r ± 2a√r = 0 and r² − 6r + 8a√r − 3a² = 0 respectively.

## 2. Observer and time

The ingoing Kerr coordinates are V = t + r★ and ψ = φ + χ, with dr★/dr = B/Δ and dχ/dr = a/Δ. Outside the horizon, the primitives are differences of logarithms. We convert the disk events using those primitives. The observer never needs a divergent Boyer–Lindquist time at crossing.

In the local zero-angular-momentum frame the angular velocity is ω = −gₜφ/gφφ = 2ar/A. Outside the horizon the lapse α = √(ΣΔ/A). Before the plunge the camera stages a sequence of local observing events on a designed path. It is not a single dynamical spacecraft orbit. Its center of projection, field of view, roll, clock and position move along smooth curves. A radial boost blends into the freely falling observer.

At film time 60 s the observer is at r = 8. The next 7.55 screen seconds compress 47.65511496 s of proper time to the horizon. The geodesic continues briefly inside. It has specific energy 1, axial momentum 0 and timelike Carter constant 0. Its latitude remains constant. With W = √(2rB), define F = B/(B + W). Then

    Σ dr/dτ = −W
    Σ dV/dτ = B F − a² sin²θ
    Σ dψ/dτ = a (F − 1)

The algebraic cancellation (B − W)/Δ = B/(B + W) removes the divergent terms. Rain::step integrates this system by RK4. Rain is constructed relative to the crossing, so the first frame at the horizon is frame 2026 at 67.55 s. The display fades between 67.57 and 67.73 s. There is no physical black flash on crossing. The last camera events are well before reaching any singularity.

A signed cos(latitude) and the corresponding azimuth chart keep the camera basis continuous over a pole. The frame-dragging angular speed and the boosted tetrad affect each ray. For eastward, northward and inward components X, Y, Z of a unit viewing direction, h = √(A/Σ), v = √(2rB/A) for full infall and J₀ = αγ. With observed frequency one,

    L = −h sinθ X
    E = J₀(1 − vZ) + ωL
    pθ = √Σ Y
    Q = pθ² + μ²(h² X² − a² E²)

J₀ = 1 in the rain frame. At and inside the horizon the code uses the regular continuation of these combined expressions. The auxiliary v there is algebraic. It is not a measured velocity relative to a stationary observer inside the horizon. The camera's angle of view and roll remain directorial choices, including during free fall.

## 3. Kerr photon trajectories

Normalize photon frequency in the camera frame. The arriving future photon has E = −kₜ and L = kφ. Trace back from detection. In Mino time, with P = BE − aL and K = Q + (L − aE)²,

    (dr/dλ)² = P² − ΔK
    (dθ/dλ)² = Q + cos²θ (a² E² − L²/sin²θ)

The implementation avoids sign changes at radial and polar turning points. It uses s = Cλ, C² = Q + L² + (6 + a²)E² + 10⁻¹⁴. Set e = E/C, l = L/C, q = Q/C², k = K/C². Primes below mean derivatives with respect to s, increasing into the past. With u = 1/r the differentiated radial polynomial is

    u″ = (a²e² − q − l²)u + 3ku² − 2a²qu³

Remove the common azimuthal rotation and let n be the angular unit vector with z = μ. Its residual azimuth rate is −l/(1 − z²). The regular Cartesian ODE is

    n″ = −(q + l² + 2a²e²z²)n + a²e²z ẑ

No polar-axis division enters this ODE. A separate angle and the vector azimuth recover ψ. In the code set b = 1 + a²u², d = 1 − 2u + a²u², p = be − alu². Then

    f = (p + u′)/d = ku²/(p − u′)
    (extra azimuth)′ = a(e − f)
    (V_camera − V)′ = bf/u² + a[l − ae(1 − z²)]

The two forms of f permit stable evaluation for past-directed rays coming out through the horizon. At large radii on the inward leg, the code sometimes evolves a retarded clock over a step and adds the analytic change of 2r★ to restore the advanced delay.

RK4 is used in double precision. The base step in s is 0.082. It is halved for u > 0.37 or for u > 0.24 with |u′| > 0.21. This is condition-based step refinement, without embedded local error control. The trajectory cache holds single-precision positions and derivatives for interpolation. A cubic Hermite midpoint splits each segment. The path cap is 222 base intervals. The finite cap and termination tests truncate very long, faint paths. The sky's direction is extrapolated to u = 0. The sky is steady and artistically graded. It does not carry the full spectral transfer of the disk.

## 4. Matter and evolution

Cloud IDs run from 0 to 5,242,879. Each 64-byte record has r, initial azimuth, μ, prograde angular frequency, radial width, two angular widths, opacity and seven positive emission values. Calling at(t) gives the center in the auxiliary Cartesian chart. Dynamics are analytic, so a separate position history for every video frame is unnecessary.

    Ωᵢ = 1/(rᵢ³ᐟ² + a)
    φᵢ(t) = φᵢ(0) + Ωᵢ t
    uᵗ = (r³ᐟ² + a)/√(r³ − 3r² + 2ar³ᐟ²)

These circular relations are equatorial. The latitude distribution approximates pressure support and shares the equatorial rate and uᵗ within each annulus. Each center retains its latitude. Differential rotation shears groups of clouds. Individual kernels are advected rigidly. There is no radial viscosity, magnetic stress, turbulent velocity integration, accretion through the ISCO, fluid conservation solve or GRMHD. The knots and eddies come from spatially correlated heating and differential advection.

There are 640 cohorts equally spaced in log r, from 1.937237878 to 32.5, with 8,192 records in each. The radial width is the cohort spacing. Each particle has a linear tent in log r and an anisotropic Gaussian in φ and μ, truncated at 3.1 standard deviations and normalized on the deposition grid. The initial atmosphere is stratified with a broader high-latitude population. Seven heating samples are separated by 68 GM/c³ starting at t = −46. Smooth interpolation gives correlated time variation. Outside the tabulated range only heating is held at the nearest end. The analytic orbital phase continues.

The accelerator stores particle moments. At every log r, φ, μ node it sums the extinction and seven extinction-weighted emission coefficients from the individual deposits. The resulting 640 × 1,536 × 64 array is a 3D volume, with 8 bytes per node using square-root quantization. It contains neither a projected disk nor a surface texture. The raw particle catalog remains available to inspect each record or remove one. Finite precision can merge contributions. A positive contribution to the pre-quantization sums does not guarantee that each particle is separately visible.

At a sampled event the two neighboring radii have different Ω. For each one the code evaluates its own material coordinates before interpolating,

    tᵢ = V − r★(rᵢ)
    φ_material,i = ψ − χ(rᵢ) − Ωᵢ tᵢ

This includes travel time and frame dragging. Each cohort uses its center radius in the time and angular transformations over its finite tent. Thus it is a numerical volume approximation. Computing both moments in the co-moving coordinates lets the engine retain all clouds while avoiding billions of repeated particle transformations.

## 5. Matching the previous disk

The recovered Lightfall III particle generator is retained in baseline.h. It uses a different length unit, 2 GM/c², and an inclined-orbit population. calibration.cpp generates that catalog again and evaluates the mean face-on column in log radius, the area integral of that column and a column-weighted source integral averaged over heating knots. These are comparison measures in a flat disk chart. They exclude camera exposure, viewing angle, gravitational propagation, color transformations and self-occlusion.

For the old projected Gaussian, the contribution to integrated log-radius weight is σ² × stretch × τ including the heating modulation of τ. For the new particle it is Δlog r × width × opacity / √(2π). Multiplication by 2πr² gives the area contribution in the same units. The new opacity uses a linear correction 1.0245784 + 0.02940325r, determined by matching the two column moments. The source scale 2.2410446 matches the third integral. Each cloud's mean integrated area weight is consequently about one fifth of III's. A separate exposure curve keeps highlights within the display range.

The calibration matches a defined optically thin emission proxy. Physical luminosity in watts is unspecified. The very close agreement before quantization is a result of fitting, not an independent prediction. results/audit.txt compares the saved catalog to the actual packed fields, including rounding and saturation. Differences in the escaping radiation are expected.

## 6. Transfer and display

The reference thin-disk profile uses x = r_ISCO/r and F₀ ∝ x³(1 − √x). The source also has a broader, tapered component to illuminate the outer filaments. Effective temperature uses a fourth root of a weighted sum. Temperature and intensity are in relative units. The spectral mapping, spark population, blue highlights, atmospheric light, exposure and lens glow are designed for the film.

For a circular emitter the local to camera frequency ratio is ν_em/ν_obs = uᵗ(E − ΩL). The combination g = ν_obs/ν_em includes both gravitational redshift and Doppler effects. The invariant specific intensity Iν/ν³ gives a g⁴ multiplier after integrating over frequency. This is bolometric scaling paired with an artistic color response, with no frequency-dependent plasma model.

The transfer calculation runs from the camera toward the source. It integrates the extinction and emissivity along each curved segment. The optical coefficients are normalized per fractional length dℓ/r, where dℓ = Σ(ν_em/ν_obs) ds/C. A slab of depth Δτ has opacity α = 1 − exp(−Δτ). The code uses a bounded rational approximation to this expression and the following accumulation,

    L ← L + T α g⁴ S
    T ← T(1 − α)

S includes the local source and color. The foreground transmission T suppresses obscured layers. Sampling ends effectively when T falls below 0.001. Nearly radial segments integrate the tent weights analytically, with a representative angular sample in each shell. Other paths use adaptive quadrature with a maximum of 96 samples per half-interval. Both methods treat the local source as averaged across that short slab. There is absorption and emission, without scattering or polarization.

An eight-pixel square starts with four corner geodesics. Neighboring exit directions, path lengths, escape decisions and near-critical behavior drive recursive subdivision. In smooth areas the curved paths are interpolated across the detector, with per-pixel volumetric integration. Difficult regions use local 2 × 2 sampling or four corner paths on a critical edge. Thus supersampling is spatially adaptive. The film is not an all-frame 4K render. There is a narrow spatial filter in linear light and a multiscale glow before highlight rolloff. Motion filtering uses two orbital shutter samples at the Gauss nodes when the predicted displacement is large, with a smoothly blended threshold. It approximates the shutter for moving emitters rather than tracing a second full camera path. Fast subpixel features can still shimmer.

RGB remains floating point through accumulation and optics. film.h applies a custom highlight shoulder, near-square-root display curve, mild desaturation, falloff and dither to RGB24. The final SDR encode uses a BT.709 RGB-to-YUV matrix, limited range and BT.709 tags. The two H.264 encodes are lossy. Caption layers are generated after the common RGB master, and the final seconds are clear of text.

## 7. Verification boundaries

- checks.cpp recovers the future tangent by local fourth-order differences of the integrated state. It reconstructs E, L and Q from the metric in ingoing coordinates. The normalized null residual divides |gμν kᵘ kᵛ| by the sum of the absolute contracted terms. These are absolute errors for a finite set of rays, not a bound for untested paths or RGB pixels.
- The convergence test at a fixed Mino endpoint compares changes in u and the three components of n to h/64. A separate zero-spin trace is compared with a Schwarzschild orbital-plane solution and a great circle. The observer test differentiates positions on each side of the horizon and checks E, L and the timelike norm.
- trace.cpp finds three roots in continuous detector position and Mino length. The boundary conditions are the moving particle's radius, μ and retarded phase. independent.py re-solves them with a separate six-variable exterior Boyer–Lindquist Hamiltonian and SciPy DOP853. It shares the input camera and particle, plus the starting guesses, but no C++ integrator code. Its time differences are coordinate delays between distinct emissions received at a common observation event. They are not proper times on the particle.
- visibility.cpp traces point directions with finer steps, first through the entire disk, then after removing the single target's opacity and emission from the relevant cohort in memory. The reported difference includes both attenuation and emission. T is measured from the center, including part of its own cloud. This test uses N = 384 subdivisions of the base Mino interval and includes a comparison at N = 768. It precedes shutter averaging, detector filtering, sky, exposure and encoding.
- To reproduce the source choice, run `bash select.sh` after generating the particle catalog. It finds approximate hits in cohort 350 at frame 60, queries nearby candidates, filters heavily obscured and overlapping paths and ranks by a detectability estimate. The plate illustrates a deliberately selected case. Run `bash control.sh` after the standard checks to see the earlier, heavily obscured ID 2,872,860.
- One can check an individual point direction without compiling anything via one_ray.py. This uses a supplied detector coordinate and integration length. It is a forward check of the boundary residual using a separate formulation, not an independent search for all possible images.
- results/comparison.txt separates exact same-system RGB reproduction from compression error. results/verification.txt describes decoded samples, timestamps, end-of-film darkness and frame changes. Frame-level checks cannot prove the absence of all visible artifacts.

## Further reading

The implementation follows the separated Kerr equations. These are mathematical references only. The project includes its own integrator.

- S. E. Gralla and A. Lupsasca, [Null geodesics of the Kerr exterior](https://arxiv.org/abs/1910.12881).
- C. Doran, [A new form of the Kerr solution](https://arxiv.org/abs/gr-qc/9910099), for free-fall coordinates. The code uses ingoing Kerr V and ψ.

