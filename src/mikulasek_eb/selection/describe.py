"""An informal, human-readable guess at the kind of system a `Features` record came from.

Pure flavour text: it reads an already-measured ``Features`` record and writes a short
paragraph about it, in plain language. It does not measure anything new, and nothing in
``propose_candidates`` or the tiered search reads its output back. Treat it the way you
would treat a quick glance at the folded curve, not a classification: every read here can
be wrong (noise, an unlucky inclination, a feature that failed to measure), so it always
hedges ("looks like", "presumably") rather than asserting.
"""

from __future__ import annotations

from .features import Features

OCON_SIGMA = 3.0
"""Maxima-difference significance above which an O'Connell effect is mentioned."""

PARITY_SIGMA = 3.0
"""Odd/even significance above which a period-doubling hint is mentioned."""

OFFSET_SIGMA = 3.0
OFFSET_MIN = 0.005
"""Secondary-offset thresholds (significance and cycles) for an eccentricity hint."""

SHALLOW_DEPTH_RATIO = 0.3
"""A2 / A1 below this is called "much shallower" rather than just "shallower"."""

LOW_POINTS_PER_FWHM = 5.0
"""Below this many points per eclipse width, a low-resolution caveat is added."""

GAMMA_FLAT_HINT = 1.8
"""Gamma estimates at or above this (and not already flagged flat-bottomed) are called boxy."""

OOE_FLAT_HINT = 0.1
"""``ooe_amplitude_over_depth`` below this is called close to flat, above it continuous."""


def describe_lightcurve(features: Features) -> str:
    """A short paragraph guessing what kind of eclipsing system this looks like.

    Built only from fields already in ``features`` (geometry, shape, variation,
    ephemeris, sampling) -- it does not re-measure or re-derive anything. A feature
    that was not measured (``None``) is simply left out of the description rather
    than guessed.

    Args:
        features (Features): A record from ``extract_features``.

    Returns:
        str: One short paragraph, plain language, hedged throughout. Never empty.
    """
    g, sh, v, e = features.geometry, features.shape, features.variation, features.ephemeris
    settings = features.settings
    sentences = []

    # Note: "separated_eclipses" only measures how much of the cycle the two eclipse
    # windows cover; it says nothing about whether the rest is flat (the proximity
    # effect can be strong even with small windows, as V477 Lyr shows). Flatness is
    # judged separately below, from ooe_amplitude_over_depth.
    if v["contact_candidate"]:
        sentences.append(
            "Both eclipses are close in depth and the two stars are close together: "
            "consistent with a contact (W UMa / EW-type) binary."
        )
    elif v["separated_eclipses"]:
        sentences.append(
            f"The eclipses occupy only a small part of the cycle (about "
            f"{v['eclipse_coverage']:.0%} of it), a detached, Algol-like (EA) geometry."
        )
    else:
        sentences.append(
            "The eclipses occupy a large part of the cycle and the two depths differ: "
            "more of a Beta Lyrae (EB), semi-detached look than a clean Algol."
        )

    ooe = v["ooe_amplitude_over_depth"]
    if ooe is not None:
        if ooe > OOE_FLAT_HINT:
            sentences.append(
                f"Between the eclipses the brightness keeps varying by about {ooe:.0%} "
                "of the primary's depth: a continuous, proximity-like variation, not a "
                "flat baseline."
            )
        else:
            sentences.append("Between the eclipses the brightness is close to flat.")

    if g["A2"] is None:
        sentences.append(
            "No convincing secondary eclipse turned up: either it is too shallow for "
            "this noise level, or this is a single-lined or non-eclipsing case."
        )
    elif g["depth_ratio"] is not None and g["depth_ratio"] < SHALLOW_DEPTH_RATIO:
        sentences.append(
            f"The secondary is much shallower than the primary "
            f"(A2/A1 = {g['depth_ratio']:.2f})."
        )

    gamma = sh["gamma_estimate"]
    dist = sh["gamma_match_distance"]
    if gamma is not None and dist is not None and dist <= settings["gamma_match_tol"]:
        if sh["flat_bottom"]:
            sentences.append(
                f"The bottom of the primary looks flat (Gamma around {gamma:.1f}), "
                "the kind of shape a total or annular eclipse leaves."
            )
        elif gamma >= GAMMA_FLAT_HINT:
            sentences.append(
                f"The eclipse bottom looks fairly broad and boxy (Gamma around {gamma:.1f})."
            )
        elif gamma < 1.0:
            sentences.append(
                f"The eclipse bottom looks sharp and pointed (Gamma around {gamma:.1f})."
            )
        else:
            sentences.append(
                f"The eclipse has a fairly ordinary, rounded bottom (Gamma around {gamma:.1f})."
            )
    elif gamma is not None:
        sentences.append(
            "The quick shape estimate did not match any known profile well here, so "
            "no guess about the eclipse shape is offered."
        )

    if v["maxima_significance"] > OCON_SIGMA:
        sentences.append(
            "The two maxima differ measurably (an O'Connell effect), often a sign of "
            "starspots or asymmetric heating."
        )

    off = g["secondary_offset"]
    if off is not None and off["err"] is not None:
        if abs(off["value"]) > OFFSET_MIN and abs(off["value"]) > OFFSET_SIGMA * off["err"]:
            sentences.append(
                f"The secondary sits {off['value']:+.3f} cycles from phase 0.5, hinting "
                "at an eccentric orbit."
            )

    doubled = [
        kind for kind, p in e["parity"].items()
        if p is not None and p["significance"] > PARITY_SIGMA
    ]
    if doubled:
        sentences.append(
            "Odd- and even-numbered eclipses differ (" + ", ".join(doubled) + "): "
            "the true period might be twice the one assumed."
        )

    pf = g["points_per_fwhm"]
    if pf is not None and pf < LOW_POINTS_PER_FWHM:
        sentences.append(
            f"Worth a pinch of salt: only {pf:.1f} points per eclipse width, so some "
            "of this could be noise rather than real shape."
        )

    return " ".join(sentences)
