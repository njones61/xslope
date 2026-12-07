"""Page config: docs/verification/rs2.md (RS2 finite-element corpus).

Figure mode: ``panel``.  Every figure on this page is produced by one figure
builder with a fixed set of layouts — a 2x2 composite (inputs, mesh, max shear
strain, displacement vectors), a side-by-side LEM pair, or an inputs-only single
axes — so the caption makes a checkable claim about how many panels the reader
will see, and the classifier reads that claim back off the PNG.
"""
from ..config import PageConfig

CONFIG = PageConfig(
    name="rs2",

    # Cross-scope comparisons: the two numbers live in different sentences, or
    # in a table the sentence refers to.  Each entry spells both out and is
    # re-derived.  Several are deliberate vendor-against-vendor statements the
    # page makes in its own voice rather than XSLOPE-against-source.
    #   (printed, distinctive substring of the line, value-for, value-against)
    whitelist=[
        # RS2 against itself: the section's two vendor columns, read out of the
        # table the sentence sits under.
        ('+6.1', 'vendor answers are 6.1% apart', '1.05', '0.99'),
        ('+1.1', 'The two vendor numbers landing within', '1.9', '1.88'),
        ('+2.5', 'the three answers agree within', '1.25', '1.219'),
        ('+15.6', "above Slide2's own Spencer on an identical slope", '1.11', '0.960'),
        ('+3.0', 'one count in the last place', '0.34', '0.33'),
        ('+23.2', 'GEO FEM reads 23.2% above', '1.17', '0.95'),
        ('+11.3', 'above PLAXIS on #58 case 3', '0.59', '0.53'),
    ],

    # Absolute factor-of-safety differences whose partner value the page does
    # not print (a measurement stated on its own).
    # Published values quoted in prose beside the row's own lock: RS2's native
    # shallow rebuild of problem 43 is a different model's number.
    untagged_allow=[
        # VP51 is an LEM row; the vendor catalog's RS2 SSRM value is quoted, not scored.
        ('1.22', 'the RS2 SSRM value of 1.22 in the catalog'),
        ('1.19', 'The 1.19 published for this problem'),
        # Source papers' own numbers quoted in prose, each named as the paper's:
        # El-Ramly et al.'s deterministic Bishop on measured band pressures
        # (RS2-25, shown, not scored); Cheng et al.'s Fig. 13c value for the
        # surface RS2-61's case-3 window does not reach; the low end of the
        # paper's Table 4 range for Phase on RS2-62 Analysis III; and the paper's
        # own strength-reduction value on RS2-63, recorded, not a referee.
        ('1.30', "so the paper's 1.30 answers a different water"),
        # RS2-25: the 1.31 both vendor manuals quote, El-Ramly et al.'s Monte
        # Carlo mean on another surface (it sat inside the VP33 lock's tolerance
        # until the lock moved to 1.321)
        ('1.31', 'The 1.31 both'),
        ('1.415', 'toe-to-top-crest surface of Fig. 13c (Cheng 1.415'),
        ('0.74', 'inside the 0.74–0.84 the paper reports for Phase'),
        ('1.47', "The paper's own strength-reduction result for this slope is 1.47"),
        # RS2-49's published spread needed two entries here while its section
        # printed those numbers in prose alone. The section now opens with the
        # same table a locked row has — referee and RS2 SSR, XSLOPE reading
        # "no lock" — and an authority column is read as published already.
    ],

    abs_bounds=[
    ],

    # Percentages spelled in words.  Each is a QUALITATIVE characterisation, not
    # a comparison of two printed factors — adjudicated once and named here, so
    # that a new worded percentage fails until someone reads it.
    worded_ok=[
        "agreeing to a quarter of a percent",
    ],

    # Statements of a BOUND or a SHARE rather than a comparison of two printed
    # factors: no pair exists to re-derive, so each is named here explicitly.
    bounds=[
        ('+14', 'by 14% at 12.5 kPa'),
        ('+25', 'by 25% at 5 kPa'),
        ('+43', 'by 43% at 1 kPa'),
        ('+3', 'worth ~2–3% here'),
        ('+1', 'stages land within 1% of'),
        ('+1.4', "fitted to Slide2's water levels for this dam, sit within 1.4% of RS2's"),
        ('+1.4', "Its frames sit beside RS2's as context, within 1.4% of each"),
        ('+2.3', 'within 2.3% of RS2 at all three thicknesses'),
        ('+2.2', 'that still lands within 2.2%'),
        ('+3.5', 'Every case lands within 3.5% of unity'),
        ('+20', 'runs about 20% low'),
        # RS2-18: a bound over both cases against the scored vendor column.
        ('+0.8', "lands within 0.8% of RS2's own model"),
    ],

    # Flac3D is one of the four programs the RS2-62 tables carry as published
    # columns; the base authority vocabulary does not name it.
    auth_hdr_extra=["Flac3D"],

    locked_value_re=r"(?:SSRM|Spencer|Bishop|k꜀|FS)\s+\**(\d+\.\d{3})",

    # Three section headings are named by summary rows carrying different dots.
    # In each case the heading covers more than one row of the manual, so the
    # dot it opens with is the one the section's own locked comparisons set.
    heading_dot_multi=[
        # "RS2-68" is Parts I-III problem 68 (row 68) and Part IV's VP62 and VP63
        # (rows 62 and 63), which share its build.  The Part IV rows score the
        # limit-equilibrium k꜀ only, 🟢; row 68 also scores the finite element
        # k꜀ against RS2's, and Case 3's −5.6% makes the section 🟡.
        ('rs2-68', '🟡'),
        # "RS2-39/41/43" builds problems 41 and 43, both 🟢; problem 39 (and its
        # Part IV twin, row 76) is deferred with no lock of its own, which is
        # what its ⊘ says.  The section's locked comparisons are the 🟢 pair.
        ('rs2-39', '🟢'),
        # "RS2 Part IV VP65 / VP66" carries the two upstream-pool dams of one
        # family in a single section, because what separates them is one
        # argument about how each is watered.  VP66 (row 66) is the section's
        # locked comparison, 🟢; VP65 (row 65) is reported against a
        # zone-constrained vendor factor and carries no lock, which is its ⊘.
        ('p4-vp65', '🟢'),
    ],

    figure_mode="panel",

    # On a jointed model the composite's fourth panel is the scaled deformed
    # mesh rather than an arrow field — the blocks the joints cut, drawn where
    # they moved to — so those captions name that panel instead of the
    # displacement vectors the base classifier reads as the four-panel form.
    caption_rules=[
        ("the deformed mesh at the critical srf", "four"),
    ],

    # Figures that are not model/mechanism plots: their captions describe a
    # diagnostic, so no panel form is claimed and none is required.
    caption_exempt={
        "images/rs2_67_fielddiff.png",
    },
)
