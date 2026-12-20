"""Use excerpts from the actual source tree so the post's code is checkable."""
from pathlib import Path
from textwrap import indent,dedent
def snippet(file,start,stop):
    t=Path(file).read_text()
    i=t.index(start)
    return indent(dedent(t[i:t.index(stop,i)]).strip('\n'),'    ')
intro="""**Lightfall IV | One particle, three images around a spinning black hole**

At 2.017 seconds, freeze the video. Three rays arriving together at the camera intersect the center of the same orbiting particle, ID 2,871,342. The shortest path sweeps through 178.2° in azimuth. The longest of the three winds through 590.1°. Along that route we see the particle as it was 126.28 seconds earlier, measured in Boyer–Lindquist coordinate time.

That was the test I wanted to be able to run on this one. The annotated PNG marks the computed centers. A center can be obscured or smaller than a pixel. After removing just this particle and repeating the radiative transfer, the calculated point brightness fell along all three directions. For path C the transmission from the center is about 0.42% in a fine point-ray integration. This is a more sensitive calculation than the position of the image. Halving the final step again changed that fraction by less than 10⁻⁷.

I asked ChatGPT to write, execute and test a numerical renderer. It reused parts of my Lightfall III project, including the procedural sky, typography, film response, noise and music synthesis. The old Schwarzschild solver was replaced. The new C++20 code generates the scene. FFmpeg encodes the finished RGB frames and sound. No image or video generator, external footage or prebuilt black-hole renderer.

**What is simulated**

M = 10⁶ M☉, a* = cJ/(GM²) = 0.95. Set G = c = M = 1, so a = 0.95 and one time unit is 4.92549 s.

* Outer horizon r₊ = 1 + √(1 − a²) = 1.312250.
* Equatorial circular photon orbits r = 1.386281 prograde and 3.955347 retrograde. The Kerr photon region has more orbits than these two.
* Prograde ISCO r = 1.937238. The marginal stability condition is r² − 6r + 8a√r − 3a² = 0.
* Ω = 1/(r³ᐟ² + a). At the ISCO, 2π/Ω corresponds to 112.85 s on the distant clock.

The camera launches null rays backward. The conserved quantities are E, Lz and Carter Q. Write Δ = r² − 2r + a², P = (r² + a²)E − aLz. In Mino time λ,

(dr/dλ)² = P² − Δ[Q + (Lz − aE)²].

The actual C++ integrator in kerr.h uses u = 1/r and a scaled Mino parameter. Lowercase e, l are rescaled E and Lz. q and k are rescaled Q and Q + (Lz − aE)². Differentiating the radial polynomial avoids choosing a square-root sign at turning points.

@RHS@

The angular direction evolves as a unit vector, which lets the camera pass over the pole. Frame dragging enters both the local observing frame and photon azimuth. The final two derivatives above track the clock and the extra azimuth. One branch evolves a retarded clock temporarily, with an analytic correction at the end of the step.

**Where are the particles?**

This is the record in clouds.h.

@PARTICLE@

640 logarithmic radial cohorts × 8,192 records = 5,242,880. The generated catalog is 320 MiB. The generator checks every ID and deposits every cloud at positive weight. A second program rereads the file and checks that every center moves.

A cloud has a triangular radial profile and Gaussian profiles in azimuth and height. In each rotating cohort the clouds keep their relative positions. That makes it possible to accumulate their opacity and seven emission samples into a 640 × 1,536 × 64 volume once, then evaluate the moving volume at the emission time along each ray. Adjacent radii rotate at different speeds, shearing the bright structures.

From medium.h, after converting the ray event to the material frame,

@DRIFT@

The renderer evaluates a front-to-back approximation to dI/dℓ = j − κI. A slab transmits exp(−Δτ) of the radiation behind it. The code approximates the exponential with a rational function. Photon frequency is normalized to one at the camera, so g = ν_obs/ν_em = 1/[uᵗ(E − ΩLz)]. Frequency-integrated intensity scales as g⁴.

@LIGHT@

It adaptively splits bundles of rays where neighboring paths diverge, then integrates the particle volume along the reconstructed paths. Some pixels get four samples. The solver has finite step sizes, interpolation, quantized coefficients and a cutoff for long paths. The film can't resolve infinitely many higher-order images.

**What is artistic?**

This is Kerr ray tracing through prescribed matter. There is no GRMHD, self-gravity, magnetism, viscosity or solved inflow. Off-plane gas shares the equatorial orbital rate. I used correlated procedural heating, a thin-disk-inspired flux plus a broader component, and a gold-to-blue color grade. The temperatures and brightness aren't calibrated observations.

The opening orbit is choreographed. From 60 s onward the observer follows E = 1, Lz = Q = 0 free fall in ingoing Kerr coordinates. With Σ = r² + a²cos²θ,

dr/dτ = −√[2r(r² + a²)]/Σ.

From r = 8 the observer experiences 47.655 s before crossing. This is compressed into 7.55 s of screen time. The cut to black is an editing choice.

The soundtrack, The Weight of a Second, is synthesized from oscillators, formants, resonant noise and a generated hall impulse response in Python, NumPy and SciPy.

**How to check it**

At production steps, 520 points on 13 rays gave a maximum normalized null residual of 9.89 × 10⁻⁷. The denominator is the sum of the absolute metric terms. The invariant tests reconstruct the tangent from the trajectory. Halving the step reduced the selected endpoint error by a factor of 15.8.

An independent SciPy Hamiltonian integration re-solved the moving-emitter boundary problem. For those three rays, the maximum difference from the production integrator was 0.000161 pixels and 70 μs in travel time. This tests the continuous ray equations. It doesn't establish that level of accuracy for the interpolated pixels.

Here is a standalone check for path C. Paste into Python 3. No libraries to install. It takes the detector position and Mino interval from the solution and checks the moving cloud's position at the retarded time using a different set of equations. Expect about 416.863 s of travel time.

@CHECK@

The source ZIP has the full solver, the clean and annotated rendering workflow, validation logs and all music code. Run `bash quickcheck.sh` for the tests or `bash still.sh 60` for the frame. The build instructions are in README.md.
"""
for marker,src in [
    ('@RHS@',snippet('kerr.h','  double u=p.u, z=p.z','\n }\n inline void step')),
    ('@PARTICLE@',snippet('clouds.h','struct Particle {','\nstruct Band')),
    ('@DRIFT@',snippet('medium.h',' float time=t-r.star;','\n // Two-point')),
    ('@LIGHT@',snippet('medium.h',' float odd=tau*','\n}\ninline void apply')),
    ('@CHECK@',indent(Path('one_ray.py').read_text().rstrip(),'    '))]:
    intro=intro.replace(marker,src)
assert len(intro)<9800
Path('Lightfall_IV_Reddit.txt').write_text(intro)
print(len(intro),'Unicode code points,',len(intro.encode()),'bytes')

