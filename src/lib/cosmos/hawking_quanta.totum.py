"""Why a horizon shines: modes that mix give a Planck spectrum at T = kappa / 2 pi.

A horizon has a pull, kappa (for a black hole the surface gravity, for an accelerated observer
the acceleration a). Waves that leave it for far away, or that reach the observer, are a mixture
of positive and negative frequency. Their mixing has two parts, written with the coefficients
alpha and beta of Bogoliubov:

- the two coefficients have |alpha|^2 - |beta|^2 = 1, which is what keeps bosons bosons
  (`unit_norm`);
- they are tied by |beta|^2 = e^(-2 pi omega / kappa) |alpha|^2, for a wave of frequency omega
  (`mode_mixing`; Hawking, 1975, and Unruh, 1976).

Those are the only things taken from the papers. The number of quanta in the mode is |beta|^2, so
the rest is proved here for every omega above zero and every kappa above zero:

- the number is 1 / (e^(2 pi omega / kappa) - 1), the Bose-Einstein number at T = kappa / 2 pi in
  units where hbar = c = k = 1 (`bose_einstein_number`, `quanta_in_a_mode`). It is
  the same number as `identical_particles.mean_occupation` gives for bosons without a filling
  level, which a theorem checks;
- without |alpha|^2 - |beta|^2 = 1 there is no such number, and the prover refuses it;
- a black hole whose entropy is `eta` times its area has the temperature of
  `rotating_black_holes.heat_per_entropy`. With T = kappa / 2 pi from above, eta must be 1/4
  (`the_entropy_must_be_a_quarter_of_the_area`), which is the number that Bekenstein and Hawking
  took from their calculations, here for every mass and every turn;
- an accelerated observer sees the same spectrum with kappa replaced by a, so Unruh's temperature
  is hbar a / (2 pi c k), and the pull of a black hole without turn gives `temperature`
  of `rotating_black_holes`.

Left out: it needs a horizon that formed long ago, so that the waves came from far inside it, a
field that does not interact, and no back-reaction on the hole, so the hole does not change while
it shines. The mixing relation is taken from the papers, not derived here from a field equation.
The units of the proofs have hbar = c = k = 1, and pi is an unknown above 3, which stands for
every number in its place, and so for pi.
"""

_constants = use("constants")
_hbar, _c, _boltzmann = _constants.reduced_planck, _constants.speed_of_light, _constants.boltzmann
_gravity = _constants.gravitational
_holes = use("rotating_black_holes")
_identical = use("identical_particles")
_stars = use("stars")

_HAWKING = "Hawking, Commun. Math. Phys. 43, 199 (1975); Unruh, Phys. Rev. D 14, 870 (1976)"
_NORM = "Hawking, Commun. Math. Phys. 43, 199 (1975), the commutation relations of the field"

# The squares of the coefficients, and the weight e^(-x) of the mixing, with x = 2 pi omega / kappa.
_alpha2, _beta2, _weight = unknown("alpha2"), unknown("beta2"), unknown("w")


def thermal_exponent(frequency, pull, circle):
    """The power of e in the mixing, 2 pi omega / kappa. `circle` is pi or an unknown above 3."""
    return 2 * circle * frequency / pull


def mixing_weight(frequency, pull, circle):
    """The weight of the mixing, e^(-2 pi omega / kappa): how much of |alpha|^2 is |beta|^2."""
    return exp(-thermal_exponent(frequency, pull, circle))


def hawking_temperature(pull, circle):
    """The temperature of a horizon with this pull, kappa / 2 pi, in units of hbar = c = k = 1."""
    return pull / (2 * circle)


def planck_number(frequency, temperature):
    """How many quanta of a mode are in a body at rest at this temperature, with hbar = k = 1."""
    return 1 / (exp(frequency / temperature) - 1)


def pull_of_a_still_hole(mass_):
    """The pull at the edge of a hole without turn, c^4 / (4 G M), as an acceleration."""
    return _c**4 / (4 * _gravity * mass_)


def temperature_of_pull(pull):
    """The temperature of a horizon with this pull as an acceleration: hbar kappa / (2 pi c k)."""
    return _hbar * pull / (2 * pi * _c * _boltzmann)


def _small_weight(alpha2, beta2, weight):
    """The weight e^(-2 pi omega / kappa) is between 0 and 1, and the square of alpha is above 0."""
    return weight > 0, weight < 1, alpha2 > 0, beta2 >= 0


def _squares(alpha2, beta2):
    """The square of the size of beta is not below zero."""
    return beta2 >= 0


_example = [_alpha2 == 2, _beta2 == 1, _weight == exact("1/2")]


@law(when=_small_weight, over=(_alpha2, _beta2, _weight), source=_HAWKING, example=_example)
def mode_mixing(alpha2, beta2, weight):
    """|beta|^2 = w |alpha|^2, with w = e^(-2 pi omega / kappa) for a wave of frequency omega.

    The modes that leave a horizon of pull kappa mix positive and negative frequency like this
    (Hawking, 1975), and the modes of an observer with acceleration a do the same with kappa = a
    (Unruh, 1976). Put `mixing_weight(omega, kappa, pi)` in for w. It holds for a horizon that
    formed long ago, a field that does not interact, and a hole that does not change while it
    shines.
    """
    return beta2 == weight * alpha2


@law(when=_squares, over=(_alpha2, _beta2), source=_NORM, example=[_alpha2 == 2, _beta2 == 1])
def unit_norm(alpha2, beta2):
    """|alpha|^2 - |beta|^2 = 1: what keeps the commutation relations of the bosons of the field."""
    return alpha2 - beta2 == 1


@law(
    when=_small_weight,
    over=(_alpha2, _beta2, _weight),
    from_=[mode_mixing, (unit_norm, (_alpha2, _beta2))],
    example=_example,
)
def mixing_gives_the_number(alpha2, beta2, weight):
    """The number of quanta in the mode, |beta|^2, has |beta|^2 (1 - w) = w.

    With w = e^(-x) this is |beta|^2 = 1 / (e^x - 1). The theorems below put that in.
    """
    return beta2 * (1 - weight) == weight


def number_in_the_mode(weight):
    """The number of quanta |beta|^2 that the laws leave for a weight w: w / (1 - w)."""
    return weight / (1 - weight)


@theorem
def the_two_laws_leave_one_number_in_the_mode():
    """For every weight between 0 and 1, |beta|^2 is w / (1 - w), and |alpha|^2 is 1 / (1 - w)."""
    # The squares of the coefficients and the weight of the mixing.
    alpha2, beta2, weight = unknown("alpha2"), unknown("beta2"), unknown("w")
    case = [alpha2 == 2, beta2 == 1, weight == exact("1/2")]
    # The laws are called once their range is given, so each is a `given` of its own.
    with (
        given(alpha2 > 0, beta2 >= 0, weight > 0, weight < 1, example=case),
        given(mode_mixing(alpha2, beta2, weight), unit_norm(alpha2, beta2), example=case),
    ):
        return show(beta2 == number_in_the_mode(weight)) and show(alpha2 == 1 / (1 - weight))


def _planck_at_the_horizon(omega, pull, circle):
    """Whether, for this frequency and pull, the weight is in (0, 1) and gives Planck's number."""
    weight = mixing_weight(omega, pull, circle)
    return (
        show(weight > 0)
        and show(weight < 1)
        and show(
            number_in_the_mode(weight) == planck_number(omega, hawking_temperature(pull, circle))
        )
    )


@theorem
def mode_mixing_gives_the_bose_einstein_number_for_every_frequency():
    """For every omega and kappa above zero, w / (1 - w) = 1 / (e^(2 pi omega / kappa) - 1).

    That is the Planck number of a body at T = kappa / 2 pi. So the mixing of the two laws gives
    the thermal number, at the temperature of the horizon.
    """
    # The frequency, the pull, and pi.
    omega, kappa = unknown("omega", above=0), unknown("kappa", above=0)
    return _planck_at_the_horizon(omega, kappa, unknown("pi", above=3))


@theorem
def an_accelerated_observer_sees_the_same_spectrum_at_a_over_two_pi():
    """The same law with the pull kappa replaced by the acceleration a (Unruh, 1976)."""
    # The frequency, the acceleration, and pi.
    omega, acceleration = unknown("omega", above=0), unknown("a", above=0)
    return _planck_at_the_horizon(omega, acceleration, unknown("pi", above=3))


@theorem
def the_entropy_must_be_a_quarter_of_the_area():
    """With T = kappa / 2 pi and the first law, an entropy eta A has eta = 1/4, for every hole.

    The hole gives T = dM / dS at a fixed angular momentum, which for an entropy eta A is
    kappa / (8 pi eta) (`rotating_black_holes.heat_per_entropy`). The temperature of its horizon
    is kappa / 2 pi, as the theorem above shows by the Planck number of its light. They are the
    same temperature only for eta = 1/4. Nothing is cited for the quarter.
    """
    # The mass and the turn of the hole, the entropy of each unit of its area, and pi.
    mass_, turn, share = unknown("M", above=0), unknown("a"), unknown("eta", above=0)
    circle = unknown("pi", above=3)
    case = [mass_ == 5, turn == 3, share == exact("1/4"), circle == 4]
    with given(turn**2 < mass_**2, example=case):
        pull = _holes.edge_gravity(mass_, turn)
        warmth = _holes.heat_per_entropy(mass_, turn, share, circle)
        with given(warmth == hawking_temperature(pull, circle), example=case):
            return show(share == exact("1/4"))


entropy_share = exact("1/4")
"""The entropy of a hole per Planck area of its edge: the number that
`the_entropy_must_be_a_quarter_of_the_area` proves."""


@theorem
def the_number_in_si_is_what_identical_particles_gives_for_bosons():
    """The weight of the mixing in SI gives the number of `mean_occupation` at Unruh's temperature.

    The mode has an angular frequency of 1e12 per second and the observer an acceleration of
    1e20 m/s^2, so the exponent 2 pi c omega / a is near 0.019. The two numbers come from different
    formulas: one from the weight of the mixing, one from the energy hbar omega and the
    temperature, and they agree within the bounds of the constants.
    """
    omega, acceleration = quantity("1e12 s^-1"), quantity("1e20 m s^-2")
    weight = mixing_weight(omega, acceleration / _c, pi)
    energy, temperature = _hbar * omega, temperature_of_pull(acceleration)
    bosons = _identical.mean_occupation(energy, quantity("0 J"), temperature, False)
    return agrees(number_in_the_mode(weight), bosons)


@theorem
def the_pull_of_a_still_hole_gives_hawkings_temperature():
    """hbar kappa / (2 pi c k) with kappa = c^4 / (4 G M) is Hawking's temperature, for the Sun."""
    mass_ = _stars.solar_mass
    return agrees(temperature_of_pull(pull_of_a_still_hole(mass_)), _holes.temperature(mass_))


@theorem
def the_laws_refuse_what_is_not_a_mode():
    """A weight of 2 or more, a negative square, or a norm that is not 1 is outside the laws."""
    inside = mode_mixing.applies(exact(2), exact(1), exact("1/2"))
    return (
        inside
        and mixing_gives_the_number.applies(exact(2), exact(1), exact("1/2"))
        and unit_norm.applies(exact(2), exact(1))
        and not mode_mixing.applies(exact(2), exact(1), exact(2))
        and not mixing_gives_the_number.applies(exact(2), exact(1), exact(0))
        and not unit_norm.applies(exact(0), exact(-1))
    )
