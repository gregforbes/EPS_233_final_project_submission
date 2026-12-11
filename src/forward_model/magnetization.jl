#=

Here, we compute the magnetization of a rock from its susceptibility. The magnetization is assumed to be induced only,
with no remanence.

The following is the relation applied, from Blakely (1995) with M = chi H (Eq. 5.8) and H = F / [mu0 (1 + chi)] (Eq.
5.10):
    M = chi / (1 + chi) * F / mu0

=#

module Magnetization

using ..Config: MU0, NT2T

export induced_magnetization

### Induced magnetization of a rock, in A/m

function induced_magnetization(chi, F_nanotesla)

    return chi / (1 + chi) * F_nanotesla * NT2T / MU0

end

end
