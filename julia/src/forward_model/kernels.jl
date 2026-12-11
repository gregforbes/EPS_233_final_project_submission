#=

Here, we compute the anomaly of one cell at every observation point, for a unit magnetization (1 A/m).

Two kernels are provided, which are the prism (exact; Blakely 1995, Eq. 9.19) and the dipole (a faster approximation;
Eq. 9.18).

Axes: x north, y east, z down, in meters.

=#

module Kernels

using ..Config: CM, T2NT

export prism_top, prism_unit, dipole_unit, UNIT_KERNELS

### Blakely Eq. 9.19 for a unit magnetization: a prism with its top at z1 and its bottom at infinity.
### Returns nT per A/m at each observation point (Blakely 1995, p. 201).
function prism_top(P, x1, x2, y1, y2, z1, mhat, fhat)

    ### 1) Compute the direction products of the magnetization (m) and the field (f)

    ### Components of the magnetization direction (north, east, down)
    ma, mb, mc = mhat

    ### Components of the field direction (north, east, down)
    fa, fb, fc = fhat

    ### Cross terms of the two directions
    a12 = ma * fb + mb * fa
    a13 = ma * fc + mc * fa
    a23 = mb * fc + mc * fb

    ### 2) Compute the depth of the prism top below each observation point

    ### h is that depth; t accumulates the sum over the edges
    h = z1 .- P[:, 3]
    t = zeros(size(P, 1))

    ### 3) Sum over the four vertical edges, with alternating signs

    for (i, xe) in enumerate((x1, x2))

        a = xe .- P[:, 1]

        for (j, ye) in enumerate((y1, y2))

            b = ye .- P[:, 2]
            plus_or_minus = i == j ? 1.0 : -1.0
            r = @. sqrt(a * a + b * b + h * h)

            ### 3a) The logarithm terms

            tlog = @. (a23 / 2 * log((r - a) / (r + a)) +
                       a13 / 2 * log((r - b) / (r + b)) -
                       a12 * log(r + h))

            ### 3b) The arctangent terms

            tatan = @. (-ma * fa * atan(a * b, a * a + r * h + h * h) -
                        mb * fb * atan(a * b, r * r + r * h - a * a) +
                        mc * fc * atan(a * b, r * h))

            ### 3c) Add the contribution of this edge

            t .+= plus_or_minus .* (tlog .+ tatan)

        end

    end

    ### 4) Convert from SI units to nT

    return (T2NT * CM) .* t

end

### A finite prism for a unit magnetization: a prism with its top at z_top, minus one with its top at z_bottom.
### Returns nT per A/m at each observation point (Blakely Eq. 9.19, p. 201).
function prism_unit(P, cell, mhat, fhat)

    x1, x2, y1, y2, zt, zb = cell

    return prism_top(P, x1, x2, y1, y2, zt, mhat, fhat) .- prism_top(P, x1, x2, y1, y2, zb, mhat, fhat)

end

### A cell represented by a dipole at its center, with a moment of 1 A/m times the cell volume.
### Returns nT per A/m at each observation point (Blakely Eq. 9.18, projected on the field direction, p. 200).
function dipole_unit(P, cell, mhat, fhat)

    ### 1) Compute the center and volume of the cell

    x1, x2, y1, y2, zt, zb = cell
    Q = [(x1 + x2) / 2, (y1 + y2) / 2, (zt + zb) / 2]
    vol = (x2 - x1) * (y2 - y1) * (zb - zt)

    ### 2) Compute the distance and direction from the center to each observation point

    r = P .- Q'
    rn = vec(sqrt.(sum(abs2, r; dims = 2)))
    rhat = r ./ rn

    ### 3) Compute the field of the dipole at each point (Eq. 9.18)

    B = @. (CM * vol) / rn^3 * (3 * $(rhat * mhat) * rhat - $(mhat'))

    ### 4) Take its component along Earth's field, in nT

    return (T2NT .* B) * fhat

end

const UNIT_KERNELS = Dict("prism" => prism_unit, "dipole" => dipole_unit)

end
