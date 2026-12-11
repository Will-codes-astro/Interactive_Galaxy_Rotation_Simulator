# Website features

What the live site does, control by control. Code: `generate_interactive_html.py`
(the page's HTML, CSS and JavaScript are in `HTML_TEMPLATE`). The equations are
in [PHYSICS.md](PHYSICS.md). Keep this file in step with anything visible on the site.

The site is called **Simulating the Invisible** (the EPQ's title; top bar, browser tab and page
description). Its mark (top bar, browser tab icon, and small under every page title) is a rotation
curve that rises and stays flat through three measured points (white) while the expected curve
(cyan, dashed) falls away, drawn violet to gold for the two ideas (a design choice, added 26 Nov
2026). In the top bar it draws itself on load; under a page title it wipes in when the page opens
(neither with reduced motion or lite visuals). Shared links show `social_card.png`, a screenshot
of the homepage (Open Graph tags; see README for retaking it).

**Colour language** (26 Nov 2026, Will's choice): one colour per physical idea everywhere,
set as CSS tokens in the design-system `:root`: measured data white (`--c-data`), visible matter
cyan (`--c-visible`), dark matter violet (`--c-dm`, `--c-dm-ink` for text), MOND gold (`--c-mond`,
`--c-mond-ink`), and orange (`--c-model`) only for the model's total line (the tutorial's "orange
line") and "at the limit" warnings. MOND was orange in places (the two ideas page, timeline,
comparison table, a₀ box); it is gold everywhere now. Things that are neither idea (the galaxy
profile card, the galaxy menu badge, the sandbox's "What you have built" card) are the UI blue,
not gold. Stars stay warm, as in the 3D view. It is one file (`index.html`) split into seven pages, in this order (Will's choice, 24 Nov: the ideas are explained before they are
tested): the homepage (page id `puzzle`, menu "Home"; its section heading is "Background: from prediction
to problem"), The two ideas (heading "The two ideas"; page id `background`, menu label "Ideas" on narrow
screens), Simulator (Model setup and Simulation), Scorecard, The wider evidence (page id `evidence`, menu "Wider evidence", "Evidence" on narrow screens; its own page since 10 Dec 2026), Test your knowledge (page id `quiz`, menu "Quiz"; added 26 Nov 2026) and Method & sources. The page order is the
order of the `.page` blocks in the HTML (`showPage` reads it for the slide direction). The top menu shows one page at a time (`showPage`); each page ends with
a "Next" button (The two ideas' is the guided tour panel; Method's is "Back to the homepage"), the browser's Back button works, and a link such as
`#scorecard` or `#curvePanel` opens the right page. A hidden page keeps its
width (height 0, not `display:none`), so the 3D view and the rotation curve stay
correctly sized. Plotly (its basic bundle, `PLOTLY_URL`: scatter and bar, all the page draws, about a quarter of
the full bundle's download) and Three.js load at the end of the body, preloaded from the head, so the homepage
shows before they arrive (8 Dec 2026, for speed). If Plotly or Three.js fails to load (for example a network that blocks CDNs) or
WebGL is off, a red note at the top says which, and the page shows the homepage,
The two ideas, The wider evidence and Method as one long scroll; the Simulator and the Scorecard, which need
the libraries, are hidden, and Method shows every tab one after another. On phones (640 px or narrower) the menu uses short labels
("Home", "Ideas", "Evidence", "Method") in one row where they fit (below 420 px the logo is hidden to make room); on
narrower screens it wraps onto a second row, so every entry stays visible. The stat tiles (test stars, timeline, mass-to-light, tilt) and the Best realistic
fits switch sit just under the Simulation heading, directly above the sliders
(Will's choice), all in one row on wide screens, so the values in use stay next to
the controls that change them. From 1100 px the tiles stretch to share the full row width (the M/L and
tilt pair takes two shares), so the row lines up with the slider bar below it. On wide screens the galaxy profile card splits into
two columns (who the galaxy is | its numbers) to keep the figures nearer the top.
The gravity model choice ("Gravity model", `#modelBar`) is the first control in
the slider bar (Will's choice), so on screens at least 961 × 700 px, where that bar
sticks to the top, the theory can be changed while watching the figures and χ².
It is two colour-coded cards (Will's choice): "Dark matter halo: extra unseen
mass" (purple, like the halo line) and "MOND: gravity changes, no extra mass"
(gold). The cards set the hidden `#mondToggle` checkbox that the rest of the page
listens to. Its hint suggests trying MOND in NFW mode and gives a₀ in MOND mode.
In MOND mode the two halo sliders give way to "MOND's constant, a₀" (`#a0Control`; in the fullscreen
corner box `#fsA0Slider`), added 25 Nov 2026 so a visitor can test MOND's one value as they can the
halo's two. It is a log slider from 0.1 to 10 × 10⁻¹⁰ m/s² (its value is log10 a₀), read out in units of
10⁻¹⁰ m/s² everywhere (`formatA0`) so any value reads straight against the measured 1.20. Within 0.01
dex (`A0_SNAP_DEX`) it snaps onto its reference, the measured a₀ or, with Best realistic fits on, the
MOND best fit's, and its button ("Measured value" or "Best-fit value") puts it back there. A hand-set
a₀ counts as one tuned value (badge: "MOND, your a₀ · 1 tuned"; with best fits on, "Your a₀, with the best
fit's M/L, distance and tilt"). It goes back to its reference when the galaxy, the galaxy source or the
Best realistic fits switch changes, and the orbits follow it as they follow the halo sliders.
With MOND on, for every galaxy (preset or sandbox), the rotation curve's speed panel shades in gold
with opacity in proportion to MOND's boost at each radius (a 1% boost is all but invisible), so it is
faint near the centre and deepens outwards and covers the whole graph in every preset galaxy
("Deeper gold = bigger MOND boost", in small gold text in the empty bottom-right corner so it never
covers a curve). There is no a₀ line or ring: MOND has no switch-on point (see PHYSICS.md); the
MOND note under the model cards and the two ideas page's "What is MOND?" say MOND boosts gravity
everywhere and explain what a₀ is and where it comes from. The View panel's
"Where MOND acts" switch (off by default, shown only in MOND mode) lays the same gold into the 3D
disk plane in the graph's gold (#f2c879): each radius gets the graph's shade, the gold fades softly
to nothing beyond the data (to 1.6 × the last radius),
and a haze of faint points just above and below the plane gives it depth (a visual choice). Both
tours ask for it on the card after choosing MOND ("See where MOND acts"; sandbox: "MOND in your
galaxy"); already on counts as done. While the gold shows, the panels over the 3D view (View,
the slider box, the readouts, star labels) go solid (`.mond-zone-on`) so the gold never tints them. The
sandbox tour's "Where MOND steps in" card asks for MOND, then a heavier disk
until the gold near the centre turns very faint (the visible pull above a₀ somewhere) (MOND already chosen when the card opens counts
as done). On that card and "Spread the stars out", a finished first part's ring
turns green and fades before the second part and its ring appear. The halo shape
monitor card only asks the visitor to look at the monitor; clicking it (or Next)
moves on. Read-only cards (the sandbox intro, the sandbox totals, the halo
shape monitor, the Scorecard) get a box but no pointer arrow. A slider's box also
takes in its description lines and follows any change to their length. Switches
that are already in a card's end state when it opens (orbit lines on, gas or halo
off, already playing, fullscreen, the ejection line, MOND chosen) count as done.
Next from the sandbox tour's last card in the full tour leaves fullscreen before
Wrapping up opens. Finishing a tour (Finish on its last card, not Skip) shows a short
"Tutorial complete!" box with three stars orbiting a green tick (visual only);
it closes on its "Start exploring" button, a tap outside it, Esc, or by itself after 9 s. Its
"Take the quiz" button opens the Quiz page, so the tour ends on the before/after quiz (hidden
when the tour ends in fullscreen, where the page can't be seen). After the sandbox tour (which ends in
fullscreen) its text suggests what to try next in the sandbox instead of the quiz.

On phones (600 px wide or less) the tour adapts: the halo slider cards carry their slider on the card and scroll to the graph, a
card's control and everything it rings are scrolled into view together when they
fit above the card, the View panel opens by itself on cards that use it, and in
fullscreen the View panel and the halo slider panel show only the rows the card
names, so the galaxy stays visible. Star labels flip left before they would run
off the right edge.

On every screen size, when a value the card says to watch (χ², M/L, tilt, halo mass) is off
screen or under the card, a live copy of it sits on the card in a yellow dashed box
(`TUTORIAL_READOUTS`), so the sandbox's first card, "Build your own galaxy", shows the halo mass
without scrolling. The copies go when the card changes.

The tutorial offer appears the first time the Simulator page opens in each page
load, not over the opening story. "I've been here before" closes it for the rest
of that page load; a refresh or a new tab offers it again (Will's choice:
nothing is stored between visits). Each tour step opens the page its control is on (the last two
open the Scorecard); if the visitor moves to another page mid-tour, the card asks
them to go back and points at the top-menu entry.

The homepage opens the site, before any control. It is laid out like the front
of a paper: an eyebrow ("Galaxy rotation curves · real SPARC data"), the title "Galaxy rotation and
the missing mass problem", a two-sentence lead and a structured abstract (`.abstract`: Question, Data,
Models, Test, two by two, each cited; Data lists the preset galaxies from `__GALAXY_NAMES__` and Test
links to the Scorecard). Question is a short form of Will's research question (25 Nov 2026), and
Test names reduced χ² (χ²ᵣ), the score the badge and Scorecard show, and AIC (Akaike 1974), which
picks the winner on the Scorecard (added 4 Dec 2026 at Will's request). On 8 Dec 2026 (Will's request: beginners
first, but they still learn every term) the abstract was reworded in plain language (Models says what each idea is;
Test describes the miss before naming χ²ᵣ and AIC) and its jargon became **tappable terms** (`.term`: dark matter
halos, MOND, SPARC, NFW, error bars, reduced χ², AIC). Each is a button with a dotted underline that opens a short
plain definition (`.term-def`) with a link to where the site explains it in full (The two ideas or Method; AIC goes to "How AIC works" in Method's Score tab). One opens at a time; it closes on a second tap, a tap elsewhere, Esc (focus returns to the
term) or a page change, and is nudged sideways to stay on screen. The definitions are page text, so they show in
Will's text editor.
The hero pairs this with a
face-on galaxy drawn on a canvas (`startHeroGalaxy`): the default galaxy, every point
moving on a circle at the speed SPARC measured at its radius (straight lines between
SPARC radii). Three marked stars (where the disk pulls hardest, at 2.2 scale lengths;
halfway out; the last measured radius) carry their speed and a trail as long as the
distance they cover in 1.6 s, so equal trails mean equal speeds. A switch,
"Measured speeds" / "Visible matter only", eases every speed to the visible-matter
prediction (the puzzle figure's dashed line, standard M/L) and turns the marks cyan;
the caption, built from the data, is one sentence: the marked stars' speed range, or the edge star's two
speeds. The note under it is one line: "1 s = 40 Myr · Speeds: SPARC (Lelli et al. 2016) · Layout and
arms illustrative". Time runs at 40 Myr
per second (`HERO_MYR_PER_SECOND`). The speeds are real; where the points sit (stars
in an exponential disk of the galaxy's scale length, peak of V_disk ÷ 2.16; gas out to
the last measured radius, since SPARC's outer speeds come from gas), the two spiral
arms (a pattern turning at one rate) and the colours are visual choices, and the note
under the caption says so (short form). It animates only while on screen on the open page, and
shows a still frame with reduced motion or lite visuals. Below 900 px the galaxy
sits under the title. Four numbered steps, each with a small label (Definition, Prediction,
Observation, Hypotheses; `.step-tag`), explain
what a rotation curve is (and that orbit speed works like a scale for mass),
what astronomers expected (with the Solar System as the comparison), what they
measured (Rubin, Ford & Thonnard 1980; the step ends "That gap is the missing
mass problem", with a fold-out on how the Doppler shift and radio maps of
hydrogen give the speeds), and the two possible answers.
Beside them a figure (`drawPuzzleFigure`) plots the default galaxy's real SPARC
speeds against the speed its visible matter predicts, with the gap between them
shaded. The speeds and the "about 5 times the pull" ratio, (V_obs / V_bar)² at
the outermost point, are read from the data, not typed in. The shading is a
visual aid only. While the figure sits beside the steps (901 px and wider), it builds in the
story's order as each step reaches the reading line: the prediction line (Prediction), then the
measured points and a neutral white gap labelled "the gap" (Observation), then the gap takes the
title's violet-to-gold "missing mass" colours and is labelled "unseen mass?" (violet) and
"stronger gravity?" (gold) (Hypotheses; stage `s-ideas`, added 26 Nov 2026). The neutral gap and its label fade
out over 0.9 s as the answers fade in; if Hypotheses arrives while they are still fading in (always under
the steps, where the stages play in a row), they go at once (`pf-skip-gap`) so "the gap" never flashes up
(fixed 11 Dec 2026). The step being read
is lit (its number filled blue) and the others dim; the rail between passed numbers turns blue.
In the narrow layout the stages play in turn when the figure scrolls in.

A guess-the-edge-speed step ("Predict first") was tried on 8 Dec 2026 and removed on 9 Dec at Will's request: the figure is back to building as the steps are read. With reduced motion or lite visuals all stages show at once. The homepage ends with just "Next: the two ideas →" (Will's choice, 24 Nov: the
tour comes after the theory).

The two ideas ends with a "Now test them" panel (`.tour-cta`). "Take the full guided tour"
(`#fullTourButton`, filled, with a small orbiting-star icon that is a visual choice only) runs the simulator
tutorial and then, straight on, the sandbox tutorial and a short "Wrapping up" part ("Part 1 of 3" to
"Part 3 of 3"). The simulator tutorial's two closing cards (the Scorecard's chart, then its all-175 bar) are held back
for that last part, so the full tour ends on them. Beside it, "Explore on my own →" opens the Simulator
without the welcome offer. Opening the Simulator from the menu instead brings up the welcome offer, whose "Start simulator
tutorial" runs the simulator tutorial alone. Page "Next" buttons are pills with the arrow in a small disc;
the buttons that move a tour on (`.tutorial-primary`) are filled blue like the guided tour button.

The Galaxy menu (Model setup) chooses which SPARC galaxy
the dashboard models. Choosing a galaxy swaps in its rotation curve, rebuilds
the baryonic curve, resets the halo sliders to that galaxy's observed NFW fit,
restarts the orbit clock and re-integrates the star orbits. The selected
gravity model (NFW or MOND) is kept. The 3D stars follow the selected galaxy
too: a rough disk scale length, outer radius, bulge and visible mass are
estimated from its SPARC mass-model speeds (`anatomyFromRotation`), and these
set the star population described under "Test stars" below.

The Galaxy menu is a custom listbox (`galaxyMenuBtn`, `galaxyMenuList`; arrow
keys, Home/End, Enter/Space, Escape), so each option shows its Hubble type badge
and the preset's one-line `summary`. Under it, the galaxy profile card
(`renderGalaxyProfile`) shows a real photo of the galaxy (an SDSS colour image, CC BY 4.0, cut out
with the Legacy Surveys viewer; NGC 3109, outside SDSS's sky, a Legacy Surveys DR10 image credited "Legacy Surveys /
D. Lang (Perimeter Institute)" as the survey asks, its preset's `photo_survey` picking the credit and alt text)
from `assets/galaxy_images/<sparc id>.jpg` and inlined by the
generator as a 240 px WebP, twice the 118 px it shows at (`GALAXY_PHOTO_PX`; 8 Dec 2026, for speed); credited under it and in Method & sources; a preset with no photo shows the Hubble type
disc instead) with its Hubble type on a tag, and SPARC Table 1's values in plain words: the Hubble
type with its family and arms (`HUBBLE_TYPES`), whether there is a central bulge (from SPARC's mass model: any non-zero V_bulge, so NGC 3198 shows none although Sc galaxies often have a small one), distance (also in light-years),
flat rotation speed (also in km/h), how far out it was measured and how many
speeds, and a stars-vs-gas bar (stars ≈ 0.5 × L[3.6], gas = 1.33 × M_HI, the
helium factor SPARC uses). The stellar figure is a rough estimate (it ignores the
bulge's higher M/L). The tutorial's "Try another galaxy" step boxes the menu in blue and
puts a yellow watch box on the card.

The preset galaxies live in `galaxies.js`, a lookup keyed by SPARC id that
holds each galaxy's radii, observed speeds, error bars and gas, disk and bulge
speed contributions. There are five: three spirals (NGC 3198, NGC 2403,
NGC 7331), one low-surface-brightness galaxy (UGC 128) and one dwarf (NGC 3109, added 10 Dec 2026
at Will's request so the simulator has a galaxy where MOND fits better), each shown in the
galaxy picker and the scorecard. The generator creates it from `data/sparc/table2.dat` and `table1.mrt`; do not edit it
by hand. The generator also inlines the same code into `index.html`, so the
published page stays a single file and the Pages workflow needs no change. To
offer another SPARC galaxy, add a `GalaxyPreset` to `GALAXY_PRESETS` in
`generate_interactive_html.py` (its id must match the `Name` column of
`data/sparc/table2.dat`) and run the generator again. It reads that galaxy's rows, fits
its starting NFW halo and rewrites both files.

Model setup opens with two large choice cards: Preset Galaxies (real data,
the SPARC galaxies) and Custom Sandbox (build your own). The chosen card glows
blue; on phones they stack. Choosing Custom Sandbox opens
a builder with six anatomy sliders: stellar disk mass, disk scale length,
truncation radius, bulge mass, bulge Hernquist scale radius and gas mass. The bulge
radius is disabled while the bulge mass is zero. A "What you have built" card
above the sliders names the galaxy type (dwarf, gas-rich dwarf irregular, low
surface brightness, Sa/Sb/Sc spirals, bulgeless disk, lenticular, giant or
monster) from the star mass, bulge-to-total ratio, gas fraction and disk
surface density (`classifyGalaxy` in the generator), with a real example and
trait tags. The thresholds are rough rules of thumb. The sandbox never blocks a
configuration. Its halo shape monitor, under the rotation curve, computes
the concentration c = r200 / rs of the current NFW halo from the halo mass and
scale radius sliders and shows a "⚠️ Unusual halo shape"
badge (otherwise "✓ Typical halo shape") (also over the 3D view) whenever c falls outside 3–25
(`STABLE_CONCENTRATION` in the generator).

In the sandbox the anatomy sliders drive the rotation curve and the halo live,
every frame. The 3D stars and their orbits follow during the drag too: a
background worker recalculates them several times a second and each new set
eases in (`PhysicsEngine`, `rebuildCustomGalaxy`, `requestOrbits` and
`swapOrbits` in the generator's page script). The halo sliders work the same way. A sandbox galaxy is imaginary, so it has no measured speeds: the
Galaxy menu and profile card, the observed SPARC points, the residual bars and the χ² badge
are hidden, and the curves are drawn on an even grid of 60 radii out to
1.25 × the truncation radius, plus four radii inside the first step so every
curve starts at the centre; the radius axis starts at 0. Its CSV export leaves out the observed and
residual columns.

- Stellar disk and gas are exponential disks cut at the truncation radius, each
  holding the slider's mass inside it; the gas disk is three times more
  extended than the stars. Their speeds come from Freeman's exact Bessel
  solution for the infinite disk minus the annulus beyond the truncation
  radius (softened elliptic-integral rings); beyond it the rings alone are
  used. The bulge is a Hernquist sphere, Φ = −GM/(r + r_b), with r_b as its scale
  radius. The components add in quadrature to the baryonic curve and are
  drawn as thin dotted lines.
- The halo starts at the typical halo for the galaxy's stellar mass (the
  stellar-to-halo mass relation): M200 is
  Moster et al. (2013) inverted for the stellar mass (disk + bulge) and r_s
  comes from the Dutton & Macciò (2014) mass–concentration relation.
  The scale-radius slider runs 5 to 60 kpc (the presets' fit range); in the sandbox it stretches to twice the
  typical r_s, in 10 kpc steps (`sandboxScaleMax`), so a heavy galaxy's typical halo is never pinned to the end.
  The existing halo mass slider becomes the fine-tuning control, spanning
  0 to 5 times the baseline. Any change to the anatomy sliders resets both
  halo sliders to the new typical halo.
  The Typical halo button (under the halo mass slider) restores both. The MOND mass-to-light fit does not apply
  to a sandbox galaxy and is hidden.
- The header's Mass-to-light (M/L) and Tilt tiles are hidden in the sandbox,
  because sandbox masses are set directly rather than converted from light,
  and a sandbox galaxy has no measured tilt.

Hovering over the "?" on the M/L tile fades in a short explainer (tap or
press it on touch screens and keyboards): what a mass-to-light ratio
is, why young stellar populations have low M/L and old ones high M/L, and that
the presets' 0.5 (disk) and 0.7 (bulge) at 3.6 μm are standard averages
(Lelli, McGaugh & Schombert 2016; McGaugh & Schombert 2014), not values
measured for each galaxy, and that the Best realistic fits switch lets each
model move them between about 0.6 and 1.6 times those values. It fades out when the pointer leaves, or on ×,
Escape or a tap elsewhere.

The Tilt tile beside it shows the inclination in use (SPARC's, or the best
fit's with SPARC's in brackets) and has the same kind of "?" explainer: what
inclination is, that telescopes only see line-of-sight motion so true speed =
measured ÷ sin i, that near face-on galaxies are the most sensitive, and that
Best realistic fits may move it, paying points for each step and never past 3 × SPARC's error (Lelli, McGaugh &
Schombert 2016; Li et al. 2018). Method's first step has a matching "Correcting
for tilt" box, with the s = sin i_SPARC / sin i factor and a worked example in a
fold-out.

Test stars:

- The Test stars tile's "?" opens the same kind of hover explainer as the M/L
  and Tilt tiles: they are test particles (they feel the model's gravity but do
  not pull on each other), start on balanced orbits, can be ejected, and their
  number is a display choice.
- The default preset (NGC 3198) and the default sandbox galaxy are the
  800-star template. Other galaxies scale it by
  (visible mass / template mass)^0.5, limited to 200–2400 stars
  (`BASE_STAR_COUNT`, `MIN_STAR_COUNT`, `MAX_STAR_COUNT` and
  `STAR_COUNT_EXPONENT` in the generator). The "Test stars" header stat, the
  3D counter and the CSV export all read the active total.
- A star is ejected once it is farther than 1.5 × R_max from the centre
  (`EJECTION_RADIUS_FACTOR`), where R_max is the sandbox truncation radius or
  the outermost SPARC radius of a preset. The 3D counter shows the live count
  and the ejection radius.
- With a bulge, a share of the stars proportional to its stellar mass sits in a
  spheroidal Hernquist cluster. Each bulge star gets an isotropic velocity
  dispersion from the Jeans equation in the reference gravity, plus a little
  rotation, so the bulge is held up by pressure and stays put; disk stars start
  on circular orbits.
- Stars start on the orbits that balance a reference galaxy: the observed
  SPARC speeds of a preset, or the baryons plus baseline halo of a sandbox
  galaxy. Moving the halo sliders, or switching to MOND, changes the gravity
  under them, so they can spiral in or be ejected (try Visible matter only).
- The orbit integrator uses a cubic-spline gravitational softening of
  0.5–1.0 kpc (`SOFTENING_RANGE_KPC`; 0.5 kpc for a pure disk, following the
  bulge's scale radius when there is one), exactly Newtonian beyond 2.8 ε, so
  dense centres never meet a force singularity. Method's "What this model
  leaves out" card names both simplifications (spherical pull; softening,
  Springel 2005), and its fifth step says why velocity-Verlet keeps the energy
  error from building up.

Each simulated star is drawn as a point of light whose colour and brightness
come from a mass drawn from the Kroupa (2001) IMF (L ∝ M^3.5, T ∝ M^0.475,
blackbody colour, brightness on a log scale). Bulge stars are old (≤ 1 M☉ plus
a few red giants) and the disk gets bluer outwards (de Jong 1996). Underneath,
a diffuse glow shows the unresolved starlight: an exponential disk with the
galaxy's own scale length (Freeman 1970) and a de Vaucouleurs bulge, weighted
by their masses. Colour saturation, diffraction spikes and bloom are visual
choices only. Spiral arms are drawn, not simulated (the test stars do not pull on
each other, so the model cannot form them): two trailing logarithmic arms (pitch
18°, `SPIRAL_PITCH_DEG`) turn at one pattern speed, corotating at 3.5 disk scale
lengths with the galaxy's own speed there, while the stars move through them, as in
density-wave theory (Lin & Shu 1964). They only change brightness: disk stars above
about 3 M☉ (short-lived, so still near their arm) respond fully, lighter old stars
by about ±20% (`SPIRAL_OLD_RESPONSE`), bulge stars not at all; the disk glow, being
visible light that young stars dominate, at 0.6 strength (`SPIRAL_GLOW_RESPONSE`).
Arms fade out when gas is under 1–5% of the visible mass (`SPIRAL_GAS_FRACTION`),
since gas-poor lenticular disks have none. The opening-page galaxy follows the same
rule (gas and its few large points trace the arms strongly). Pitch, arm count and
pattern speed are visual choices; Method's "Spiral arms are drawn on" card says so. To stay smooth on large or high-DPI screens, the 3D view lowers
its render resolution in steps while frames run slow and raises it again when
there is headroom (`trackFrameTime` in the generator); 4x antialiasing is used
only on low-DPI screens at full resolution. The gear at the far right of the
top bar opens Settings, whose "High-quality visuals" tick box overrides this:
ticked fixes full resolution, unticked fixes the lowest level and turns on
lite visuals for the whole page (class `lite` on `<html>`): no animations,
transitions, blur or glow (tutorial rings lose their pulse and shadow, the
pointer rests where to act), near-solid panels over the 3D view, and no bloom
in the 3D view. Page scripts test `calmMotion()`, which is true with lite
visuals or Reduce motion (below). "Use automatic" hands control
back; in automatic mode lite visuals come on for the rest of the visit once
the resolution has dropped to its lowest level, but keep CSS transitions such
as boxes opening, which cost almost nothing (class `lite-auto`). Until it is used, the box
shows whether the automatic choice is at full quality. The choice is kept in
the browser's localStorage (`galaxySimQuality`), applied before the page
first draws, and the panel stays usable during the tour. The "Now watch it
happen" card points to it for jerky computers.

Settings also holds **Reduce motion** and **Camera glide** (`motionSetting`
in a script in the page head, so they apply before anything draws). Reduce
motion follows the computer's own setting (`prefers-reduced-motion`, live)
until the visitor ticks or unticks it; it sets class `calm` on `<html>`,
which every reduce-motion rule in the CSS keys on (no slide-and-grow boxes,
no decorative animation, the tour pointer rests where to act; the galaxy
still moves). Camera glide is the 3D view coasting to a stop after a drag
is let go (`SmoothOrbitControls`: the release speed, from the last 90 ms of
pointer events, decays at 4.5 /s); it is on by default and off when motion
is reduced. "Follow my computer" / "Use default" hand each back, and "Reset
all settings" clears all three choices. Kept in localStorage
(`galaxySimMotion`, `galaxySimGlide`).

While a halo or sandbox slider moves, the rotation curve is redrawn every frame
through Plotly's light transition path (`updateHalo(true)`); the speed axis only
grows mid-drag, and a full redraw fits the axes once the
slider settles. Residual bars are one neutral grey (their direction shows the
sign). Each bar is that point's miss in error bars, (V_obs − V_model)/σ, the term χ² squares and adds
up, so the bars and the fit badge always agree; the axis, the hover readout and the guide say so, and the fit verdicts are green, yellow and red, so neither shares a
colour with a curve (`RESIDUAL_COLOR`).

The 3D view (the "3D galaxy simulation" panel) also draws the cold gas as a faint blue cloud (the View panel's
Gas switch turns it off): an exponential disk
three times as extended as the stars, cut at R_max, whose brightness follows
the gas mass. The Reset, Face-on and Edge-on distances scale with the
galaxy (NGC 3198 keeps its original framing), and switching galaxy or mode
re-frames the camera. In fullscreen a corner panel holds Play, Restart (back
to 0 Myr and play), the clock and the two halo sliders. A small, faint readout in the top-left corner of the 3D
view shows only the ejected count and the halo r200 ("no halo" in MOND or at
zero halo mass).

The halo, time and tracking sliders sit in one bar directly above the 3D
view and rotation curve. The bar scrolls with the page (it is not pinned). On
laptops each figure is sized to fit the screen below the menu, so both figures
can be seen whole at once, and on a large monitor the bar fits on screen with
them. Once less than 60% of the bar is on screen (`SLIDER_DOCK_MIN_VISIBLE`),
the quick-controls box that fullscreen uses (`#fsSliders`: play, restart, track
a star, halo mass and scale radius, plus disk, bulge and gas mass in the
sandbox) docks in the corner of the 3D view, so a slider can always be moved
while both figures are in view. It docks on screens wider than 640 px and
never during a tutorial. In MOND only the halo sliders leave the box.
Between 961 and 1279 px the gravity model takes its own row above the four
slider columns, so readouts such as the orbit time have room, and Play shows
its icon only. Below 1200 px on laptops (and on phones) the curve's legend uses
the short names. Below 900 px the top menu uses short labels ("Ideas",
"Method") so the settings gear fits.
On phones (640 px or narrower) the order is 3D view, rotation curve, sliders, and
the rotation curve stays pinned under the menu while the sliders scroll beneath it,
so a slider's effect is visible while dragging (layout choice only). It is unpinned
while a tutorial runs, since the tutorial card needs the room. The curve's legend
uses shorter names there ("Observed", "Visible matter") so two fit on each row.

Next to the orbit timeline, "Track a star" takes a star number and rings that
star in the 3D view with its laps round the centre since 0 Myr, speed and
distance from the centre; with the view within 0.2 rad (about 11°) of edge-on,
the distance is replaced by the star's height above or below the disk, its
bob (also in the fullscreen corner panel, beside the round Play and
Restart buttons). It only reads the computed orbits. Choosing another galaxy or the sandbox clears it, since star N
is then a different star.

The dashboard offers an optional hands-on tutorial when opened. Visitors can
skip it at any point and restart it using the Simulator tutorial button beside the
Model setup heading. The tours do not reset simulator settings, with one exception: the simulator tour (alone or in the full tour) starts from visible matter alone (Dark matter halo chosen, halo mass 0, as Visible matter only does), so its first card shows the gap with no halo line giving the answer away (Will's request, 11 Dec 2026). If the tour ends before any halo is added, the fitted halo is put back.
While a card is open, every simulator control it does not name is locked
(inert and dimmed), and so are the top menu and the 3D camera's drag and zoom
(except from "Now watch it happen" until Face-on is done on "Look down on the
disk", and on the sandbox tour's "Two kinds of orbit",
where the camera moves as normal and Reset, Face-on, Edge-on and Full halo are
free too); when something is in the way, only
the control that fixes it is free. Playback speed, the info (?) buttons and the
halo-card explainers stay free. A box ring covers an opened info box only when
the box opens right beside its control, and if an opened info box would sit
under the tutorial card, the card moves to the other side. Ending or
skipping the tour unlocks everything. Instructions with several actions show
one numbered action at a time.
The welcome offer gives the tour's length ("18 short steps", filled in from the step list). The main tutorial's 18 steps start from the mass discrepancy in the rotation curve ("Spot the gap")
(measured speeds stay above the visible-matter prediction; the pointer must
cover all three stretches of the graph's right half), then add the halo
("Add a dark matter halo", done once the model reaches 90% of the
measured speeds over the outer third of the points), change its shape (at least 2 kpc left, then 2 kpc back right,
`TOUR_SCALE_MOVE_KPC`, so the jump when the thumb is grabbed off-centre never counts), then fit the halo by hand: break the fit with Halo
mass, then tune both sliders until the badge reads Close fit (Fit halo to
data stays locked; if the last card left the fit off already, part 1 just asks for a drag). For a galaxy whose published halo fit is not Close, the goal
is χ²ᵣ within 1.25 × that fit's value. Then it compares MOND, has the visitor turn its one dial, a₀ ("MOND's one dial"), and its best-fit
switch ("Test a rival idea" keeps the halo's χ²ᵣ from when the card opened and shows it, since it vanishes once
MOND is chosen). A "watch it happen" chapter then runs inside fullscreen, where the
tour card follows: hide the gas and halo, look face-on with orbit lines,
predict which of two ringed stars will finish more laps (Play stays locked
until a prediction is chosen), then watch them race (live lap counts and
speeds show differential rotation on a flat rotation curve; the lap counts start at zero when the race card
opens, so they cannot give the answer away, and start again if the clock is taken back; with less than the race's
400 Myr (`TOUR_RACE_MYR`) left on the clock, choosing a prediction takes it back to 0 Myr), type a number in the Star # box to follow any star, switch on the ejection line, remove the halo and follow
the first star to cross it (the ejection line is drawn in red), then restore the halo (to at least 90% of the fitted
halo mass, `TOUR_HALO_BACK_FRACTION`, since a smaller halo still loses stars) and zoom out to the full halo.
It ends with the Galaxy menu (whose card points to NGC 3109 as a galaxy MOND fits better), the Scorecard
(read along the chart's rows, `#scoreChart`, then press Next) and the all-175 bar (`#allGalaxies`: a close fit is consistent with an idea but doesn't prove it, and the next page has the rest of the evidence). The rings and labels are tutorial aids drawn from the
already computed trajectories; they never change the simulation. Watch steps
tick themselves off once the camera, layers or clock reach the right state. An animated pointer shows where to go on
each step; it fades out as soon as the mouse or a finger reaches the
highlighted control, and comes back only when the step points somewhere new.
Each card has one or two sentences of explanation, academic in its terms
(error bar, concentration, differential rotation) but defined as it goes, and an
"Instructions:" line asking for one action; a card with several actions
("1. … 2. …") shows one part at a time ("Part 1 of 2"), and each new part fades
in. Controls to use get a blue box; the numbers or graph to watch while doing
it (χ², M/L, tilt, the graph, the Ejected count) get yellow dashed boxes; a
slider's own value needs none, as the slider's blue box already holds it. On
"Give both their best shot" the χ², M/L and tilt boxes stay after Best
realistic fits is switched on, while those values change. A step, or one part of a many-part card, finished by dragging a slider
only counts as done once the slider is let go, so no highlight moves on mid-drag.
When a task is done the highlight turns green with one small ripple (every
finished highlight holds green 1.4 s, then fades over 1.2 s), the card
border tints green briefly, and the done message starts with a short word of
praise; a 10 s countdown (paused while a control is held, restarted by more
input) then fades to the next card (not on a card that is already done when it opens, so it can be read). Green only ever marks something done on that
card: Next skips a card without a tick, a card that opens already in its end state
(because an earlier card was skipped) only ticks once its part is undone and redone,
leaving a card clears its rings at once, and going back to a finished card shows
its message without replaying the glow. Rings and the dim layer are placed in
page coordinates, so they scroll with the page and stay locked to their
controls; only a ring on something that stays put on screen (top menu, tour
card, fullscreen) is fixed to the screen. Pop-ups the visitor opens always sit
above the tour: open Settings lifts the top bar over the rings, dim and card,
and a ring is cut away wherever an open info box, the galaxy list, the View
panel or the fullscreen slider box covers it (open info boxes are not dimmed). Back always returns to a skipped card so it
can be done. On screens wider than 700 px every card shows all its text without
scrolling: a card too long for its space widens step by step (to 540 px at
most), and in fullscreen can also grow up to just below the view buttons. On
phones the card keeps its full-width layout and scrolls if it must. A second, 8-step Sandbox tutorial covers
the Custom Sandbox: the disk (with the typical halo following its mass), bulge and gas sliders, where MOND
steps in, the halo shape monitor (what it reads and pushing a halo out of range, on one card; at an end of the slider that is still
in range, the card says to try the other end), the
halo sliders (the disk and gas cards need a drag of at least 5% of the track each way), and a last card in fullscreen (disk circles versus tangled bulge
orbits; when not yet fullscreen, the card's first instruction asks for it). It follows on from the simulator
tutorial in the full guided tour, or starts from the Sandbox tutorial button on
the simulator tutorial's last step (which opens the Custom Sandbox), or from the
Simulator tutorial button, which reads "Sandbox tutorial" while the sandbox is
open. On the slider steps whose result shows far from the slider, the card
carries a copy of every slider the step uses (`cardSlider` on the step), each
linked to the real one, and the page scrolls to the graph, 3D view or shape
monitor the current part's slider changes. Both the card's copy and the real
slider are ringed, with the same part number; when every slider part is done
but the step still waits (Score your fit's "fine-tune both"), all its sliders
stay ringed.
If a step needs a different mode (NFW or MOND, a halo above
zero, the other galaxy source, fullscreen or leaving it), the card says so and points at the control. Each halo and
time slider has a plain-language description underneath it, and the galaxy
picker shows a one-line summary with the number of measured speeds. On a keyboard,
the left and right arrow keys always navigate the tour while it is open, even
when the last control used (a slider, the Galaxy menu, a button) still has
focus; only a text box being typed in keeps them, and up and down still move a
focused slider. The highlight on a slider step rings the slider together with
its label row (name and value) and its description. Outside the tour, in fullscreen only, the arrows
step the time by 50 Myr (hold to scrub).
In MOND mode the halo mass and scale radius sliders (and their fullscreen
copies) are hidden, not greyed out, since MOND has no halo; on wide screens the
remaining time and Track a star controls share the bar in two columns. The same
rule holds everywhere: each model shows only its own controls. MOND also hides
the View panel's Halo switch and Full halo button, the Halo r₂₀₀ readout and the
"Your NFW halo" box; "Where MOND acts" shows only in MOND. Full halo also hides
while the halo mass is zero.
Best realistic fits switch (header, beside the M/L tile; presets only): off by
default, so every model uses SPARC's standard M/L, distance and tilt and the
cyan visible-matter curve is the same in NFW and MOND mode. On, the NFW and
MOND best fits each tune those under the same rules (since 10 Dec 2026 Li et al.'s
published method: points for each step from the usual value, walls at 3σ, MOND's a₀
kept at 1.20); see PHYSICS.md. It replaced the MOND-only "MOND best fit" switch.
In NFW mode, Visible matter only sets the halo mass to zero without changing
the scale radius and returns to SPARC's standard M/L, distance and tilt.
Dragging the halo mass to zero does the same, and dragging it back up
restores the fit's M/L, distance and tilt until Visible matter only is pressed; Fit halo
to data restores the halo fit for the switch's state (halo only, or the
NFW best fit's halo, M/L, distance and tilt).
Whenever the halo mass is 0 in NFW mode (preset or sandbox), the rotation curve's purple halo and orange
total lines, and their legend entries, fade out over 0.45 s (`no-halo-model` on `#curvePlot`), since the
model is then the cyan line alone; they fade back in as soon as the halo is above 0, and the graph's
readout leaves them out meanwhile. The fade is CSS on Plotly's trace groups (uids `curveHalo`,
`curveTotal`; legend entries tagged `legend-trace-<index>` after each redraw), so drags never redraw
the chart for it. Reduced motion makes it instant. MOND's line never fades (11 Dec 2026, Will's request).
The M/L tile shows the values in use and, under them, where they come from
("standard SPARC values", "NFW best fit" or "MOND best fit"); the Method page's
visible-matter formula shows the same numbers and label. The fit badge's tooltip
names the fit's distance and tilt.
The View controls start collapsed. The rotation-curve guide combines the
colour key and fit explanation. Select it or a theory box to open it. Halo
values reveal their explanations on hover or when selected with a mouse, touch,
or keyboard.

Hover explainers (the halo value cards and the M/L, Tilt and Test stars "?"
boxes) open only after the mouse rests on them for 0.35 s, so sweeping past
does not open them. Opening one halo card closes the others.

Section titles: each page's numbered section heading puts its number (with a short accent line) above
the title, so every title starts at the same left edge as the content under it.

Motion (all visual choices; Reduce motion and lite visuals turn every part off and show everything at once):
- Page changes the visitor makes (menu, Next links, Back) use View Transitions where the browser has them:
  the old page slides out and blurs, the new one slides in from the side of travel (`--nav-dir`). Changes
  made by a tour, in fullscreen, or by code are instant. The menu's highlight (`.nav-ink`) glides to the new
  entry (`placeNavInk`).
- On the reading pages (not the Simulator, so tour highlights always find their controls), sections and
  cards rise into view as they scroll in, a few at a time (`REVEAL_SELECTOR`,
  `arrive`, `revealInView`). Whatever is on screen when a page opens arrives at once, and so does whatever is
  on screen once a page is scrolled to its end (its Next button sits below the reveal line there).
- On load the homepage title's words rise in one after another ("missing mass" in a blue-to-gold gradient),
  then the lead, the abstract and the galaxy.
- The homepage figure builds up in the order of the story (`stagePuzzleFigure`). On screens wider than
  900 px it stays beside the steps as they scroll (sticky), its axes show from the start, the
  visible-matter line sweeps across once the Prediction step passes 65% of the screen height, and the
  measured points, the gap and their labels follow once the Observation step does (never less than 0.8 s
  apart). At 900 px or narrower, where it sits under the steps, both play in turn when it scrolls in. The
  149 km/s, 65 km/s and "5 times" figures count up (`setCountable`, `countUp`). The final values are always
  in the page first.
- A faint two-layer starfield drifts very slowly behind every page (`body::before`, `body::after`).
- Cards on the reading pages catch a soft light that follows the pointer (`.glow`), and small cards lift a
  little on hover.
- Tour cards: the new card's words slide in from the direction of travel with a short blur.

Pull-outs share one opening motion (a visual choice): the "?" boxes and tips,
the halo cards' notes, the View panel, Settings, the Galaxy menu and the
fold-out sections grow out of the control that opened them. Each fades in
while easing from slightly small, the "?" boxes and Settings get a soft
sheen, and their contents arrive one after another. Closing is quicker. A
halo card's note pulls out below the card like a drawer, over the content
beneath, so the page never reflows. The collapsed View panel is its open
panel clipped down to the "View" pill, so opening grows the pill into the
panel. Only opacity, transform and clip-path animate. Lite visuals chosen
in Settings and reduced motion make it a plain, instant show and hide. A hover explainer opens only once the mouse has rested on it for 0.35 s
(`HOVER_OPEN_DELAY_MS`). While a
tutorial card is up, the page is dimmed except for every control the card
names and any explainer it has opened.

Highlight boxes: each box follows its control every frame, including while it fades out green, so a box
never hangs where a control used to be. A box whose control has scrolled under the top menu is cut off at
that edge rather than drawn over it. Each card scrolls
its control to just below the top menu, a slider together with its label and value, and brings a watched
box that sits just above it (the M/L and tilt tiles) or further down (the shape monitor) into view
too. The box round the Galaxy menu grows to cover its open list, and the yellow box on the profile card
hides while the list is over it. The box round a "?" button and its explainer has square-ish corners.
The pointer fades out once a step is done.

On screens 1200 px or wider the two figure headings keep one fixed height and a long fit label wraps
inside its own space, so the graph does not move when the label changes. The stat tiles are all the same
height. With no halo (MOND, or zero halo mass) the "Your NFW halo" box drops its "hover over a value" line.

Fit badge: above the rotation curve, a word ("Close fit", "Rough fit" or "Poor
fit") sits in front of χ²ᵣ; χ² itself, the point count and the values tuned are in
the number's tooltip. The grey label beside it ends with the same plain-words gap
as the Scorecard ("about 1.2 error bars off", √(χ²/N)). Beside the badge a grey label names what is being
scored and how many values were tuned (`fitLabel`): "NFW halo fit · 2 tuned",
"NFW best fit · 5 tuned",
"Your halo" (sliders moved, with or without the fit's M/L, distance and tilt),
"Visible matter only", "Plain MOND · 0 tuned" or "MOND best fit · 4 tuned". Its
tooltip says every model uses the same settings (standard, or each model's
best realistic fit). The cut-offs (χ²ᵣ below 2, 2 to 10, above 10)
are the site's own rule of thumb (`fitVerdict`), and the guide under the graph
says so. χ²ᵣ divides by the measured points minus the values tuned to the galaxy
(`tunedCount`: the halo's 2 or a₀'s 1, plus the M/L, distance and tilt values a
best fit tunes; visible matter only and plain MOND 0); see PHYSICS.md. The k
values quoted in the Method page and the Scorecard's full scores are
written by the generator (`tuned_count_text`) from the same numbers, so they
cannot drift from the page's maths.

The Scorecard was reorganised on 10 Dec 2026 (Will's request: it had "too much info", and a visitor should see
the answer at a glance). It opens with the "Short answer" (`#scoreAnswer`, 3 Dec 2026), written by `renderScorecard`
from the AIC winners on the preset galaxies (`aicCompare`) and `DATA.all_sparc.aic`, so its numbers cannot drift: the
halo fits best on 4 of the 5 here (MOND on NGC 3109, named in brackets when MOND wins any) and 97 of 175 in SPARC,
MOND on 51. Its second line (`.score-caveat`; Will's request of 8 Dec 2026, for scientific balance; reworded
10 Dec 2026 with the published method) says in bold that how big the lead is depends on how the fits are done, that
both ideas follow the same published rules (Li et al. 2018, 2020), and that under the hard limits used before
10 Dec 2026 the lead looked about twice as big, linking to "Before drawing conclusions" in Method's Score tab.

Then one chart, "The galaxies in the simulator" (`renderScoreChart`), under a one-line intro: every galaxy's χ²ᵣ on a
log scale (0.5 up to the next power of ten above the worst score), one row per galaxy and one lane per model (visible
matter only in cyan, the halo in purple, MOND in gold, the rotation curve's colours), with the standard-values score
as a filled dot joined to the best realistic fit as a ring, over the close / rough / poor bands. A "Fits best"
column ends each row with the AIC winner (each idea's lower AIC of its two fits, as in the AIC table): a pill in that
idea's colour ("Halo", "MOND" or "Too close") and "by" the gap, with ", narrowly" under 10 points; its tooltip gives
both AICs. The caption says how AIC charges tuned values and links to "How AIC works". Galaxy names open the galaxy
in the simulator; each dot's tooltip gives its score. On arrival the halo and MOND dots slide in from where visible
matter alone sits, then the winners fade in (visual only; instant with Reduce motion or lite visuals). On phones the
axis reads 1k and 10k and each winner sits under its galaxy's name.

Then "All 175 SPARC galaxies" (`#allGalaxies`, 3 Dec 2026, Will's request): every SPARC galaxy scored with the site's
own fits by `analysis/fit_all_sparc.py` (`DATA.all_sparc`; numbers only, none of them is in the simulator), shown as
one sentence (`#allVerdict`: under the same published rules for both, the halo describes SPARC best; AIC favours it in 97 of
175, decisively in 69; MOND in 51, decisively in 13; 27 too close to call) and one bar in the ideas' colours (`#allAic`),
counted by `all_sparc_scores` in the generator.

Everything else is in one closed fold, "All the numbers" (`#scoreDetails`, a pill-shaped button):
- the AIC table (`#aicVerdict`, `aicRowHtml`, 3 Dec 2026, Will's decision): each galaxy's halo and MOND AIC (each
  idea's lower fit; the sum χ² + penalty and which fit in the tooltip) and an "AIC favours" pill, e.g. "Halo by 25.2",
  with "(narrowly)" under 10 points and "Too close to call" under 2 (`aicWinner`);
- the full scores table, in two column groups. "Standard values": visible matter only, the NFW halo fit (halo only)
  and MOND at the default a₀. "Best realistic fits": the NFW and MOND best fits. Each cell gives χ²ᵣ with its verdict
  and the root-mean-square gap in plain words ("about 1.2 error bars off", √(χ²/N)), χ² in the tooltip; the halo and
  best-fit cells list how many values were tuned and what they are, each followed by its 1σ range as +up/−down
  (`withRange`, 27 Nov 2026; its tooltip says whether it stops at a wall, at the halo's concentration or
  scale radius limit, and "only a rough guide" on poor fits) and an "at limit" tag where it reached its 3σ
  wall. MOND's best-fit cell says a₀ was kept at 1.20, and each AIC cell's tooltip shows χ², the points paid (P)
  and 2k. "Show in simulator" loads that galaxy (leaving the sandbox if needed). On phones (640 px or narrower) it
  becomes one stacked card per galaxy, with each score labelled by its column;
- "How close is each fit, across all 175?": a switch (Standard values or Best realistic fits) and one bar per model
  split into close, rough and poor (`fitVerdict`'s cut-offs; percentages on sections of 6% or more, counts in the
  tooltip), with the median χ²ᵣ beside the label and the counts under it;
- the median tables by galaxy type and by size, and the notes (why the median, without SPARC's 12 lowest-quality
  curves, fits at a limit, how the groups are cut, the MOND caution);
- a last line linking to Method's Score tab for how every score is worked out.
All scores are calculated in the page when it loads (`scoreGalaxy`), with the same functions as the fit badge, so the
two always agree. What used to explain them on the Scorecard moved to Method's Score tab on 10 Dec 2026: "How AIC
works" (`#aicFold`: the penalty, the gap, why not χ²ᵣ, the limits; PHYSICS.md, Model comparison: AIC), "What the
small ± numbers mean" (`#rangeFold`, citing Avni 1976; PHYSICS.md, Uncertainty of the fitted values) and "Before
drawing conclusions" (`#scoreNotes`). The "At a glance" table (verdict words that repeated the chart) and the "Five up
close, 175 scored" note were removed, since the chart and the all-175 block say the same. Method's "Five galaxies"
card links to `#allGalaxies`.

Predict-first cards (25 Nov 2026, so visitors work as investigators: predict, test, explain). A step's
`predict` gives a question, its options, the right answer's index and an optional `onPick` (the race uses
it to restart its clock). The tour's ring goes round the question and its answers together (`#tutorialChoices`).
The card's controls stay locked until a prediction is chosen; then the done
message (`tutorialCalled`) begins "You called it:" after the right answer, or, after a wrong one, gives
the same explanation in orange under "Not quite." and waits for Next instead of moving on by itself (after a wrong pick, every ring on that card that finishes fades orange, never green: `body.tutorial-missed`)
(`completeTutorialAction` applies this to every predict card, whichever check finishes it). Three cards
use it: "MOND's one dial" (what
a ten-times-smaller a₀ does to it; drag a₀ to within `TOUR_A0_LOW_DEX` of the slider's left end, then
press Measured value), "Which star laps more?" and "Pull the halo away" (what the outer stars will do;
the card no longer says the answer before it is asked).

The two ideas page opens with "How we got here" (`#history`, 25 Nov 2026): a timeline of nine dated
clues in the order they arrived, from Zwicky (1933) to what is still open today, each cited and
coloured by what it points to (blue the problem, purple dark matter, orange MOND, grey data and open
questions, with a key underneath). It mirrors the report's chronological story. On wide screens the
years sit along one axis (`.timeline`, a nine-column grid whose `li` are `display:contents`) with the
chosen year's story in a box under it; on phones (700 px or less) it is a vertical list with each
story under its year and the axis running past it. One story is open at a time (`.tl-pick` buttons
with `aria-expanded`; arrow keys step along), the first by default, and each ends with a link to the
card that explains it (`#evClusters`, `#puzzle`, `#ideaMond`, `#ideaHalo`, `#evBullet`, `#mMeasure`,
`#evRar`, `#evCmb`, `#evOpen`; a link to a closed fold opens it). Its dots pop in one after another when it scrolls into view (not with
reduced motion or lite visuals).

Then the two idea cards, side by side (stacked at 900 px or narrower). Since 9 Dec 2026 the rule for
both is: what a visitor needs to understand the idea shows in the card; extras sit in fold-outs (Will's
request, reversing the 26 Nov choice to fold the explanations away to shorten the page). Each card has
the one-line summary, its schematic (not real data, in the simulator's colours), then three short bold-led
paragraphs. The halo card (`#ideaHalo`): how a halo keeps the outer stars fast (Newton unchanged, the
halo's mass keeps building outwards), the NFW halo in the simulator (found in simulations of dark
matter clumping, not fitted to rotation curves; mass M₂₀₀ and scale radius r_s), and that no particle has
been confirmed (LZ's single 2.6σ event of September 2026 is named as a possible hint that could be a
fluke, here and wherever the site says no particle is confirmed), so dark matter is a hypothesis
(Bertone & Hooper 2018; LZ Collaboration 2026). Its folds: "What could dark
matter be?" (`#dmWhat`: not dim ordinary matter, from microlensing searches and the CMB's one-sixth
ordinary matter; so most ideas are a new particle), "A known weakness: the cusp–core problem" (de Blok
2010) and "Show the maths". The MOND card (`#ideaMond`): how MOND keeps the outer stars fast (same as
Newton where gravity is strong, boosted where it is very weak), one number for every galaxy (a₀ =
1.2 × 10⁻¹⁰ m/s², about 80 billion times weaker than Earth's 9.8 m/s², nothing tuned per galaxy) and
that MOND still needs unseen matter in clusters (Famaey & McGaugh 2012). Its folds: "How big does
MOND's boost get?" (the speed boost at five strengths of Newton's pull, 10 a₀ to a₀ ÷ 100, and why
gravity is already ×1.6 at a₀: the ×1 and ×√(a₀/g_N) rules agree there and the formula blends them,
×1.3 to ×1.6 depending on the formula, √1.6 ≈ 1.26 being the table's +26%) and "Show the maths".
Wording across the site presents dark matter as a proposal, not a fact (8 Dec 2026); the homepage's
"Two possible answers" says neither is proven and that most astronomers favour dark matter without a
direct detection.

"Find a₀ yourself" (`#findA0`, a full-width card since 9 Dec 2026, no longer inside a fold) follows:
text on the left, graph on the right (stacked at 900 px or narrower). The text says MOND doesn't predict
a₀, how it is measured (v⁴ = GMa₀ rearranged to a₀ = v⁴/GM) and what the dots and both axes mean,
then two cards: the measured value (1.20, 153 galaxies) and the unexplained a₀ ≈ cH₀/2π coincidence.
The graph is a log-log plot (`#a0Plot`, drawn by `setupA0Explainer`) of the gravity boost the measured
speed needs, V_obs²/V_bar² (×0.6 to ×20), against the visible pull g_N = V_bar²/R in m/s² (10⁻¹²·³ to 10⁻⁸·⁷),
with every radius of the SPARC presets as fixed dots (SPARC's standard mass-to-light ratios). A slider sets a₀
(0.1 to 10 × 10⁻¹⁰ m/s², opening at 0.25) and slides the page's own `mondVelocity` curve, the two dashed rules
and an a₀ line sideways; a "Measured value" button jumps to 1.20. The one-line readout gives the rms gap between curve and
dots as a speed and says which way to slide, or that it is the best match for these five galaxies (≈1.12 since NGC 3109 was added, ≈1.11 before; found
by scanning the slider's range; within ±0.04 dex counts as best).

Last comes the full-width "Side by side" table (`.compare-table`), placed after both ideas are explained
(9 Dec 2026): what each idea changes, values tuned to each galaxy with standard values (2 for the halo,
0 for MOND), best evidence for it and its biggest open problem, each cited.

The wider evidence (page id `evidence`) has its own page between the Scorecard and Test your knowledge since 10 Dec
2026 (Will's request to simplify the Scorecard; it moved from The two ideas to the Scorecard on 26 Nov 2026, to shorten
that page). So the story ends on the bigger picture before the quiz: the Scorecard's Next button says "Next: the
wider evidence", and this page's leads to the Quiz. Its heading is "The wider evidence" ("Beyond rotation curves: what
else points to each idea, and what is still unsolved"). One full-width box, "Four more clues", opens with the line that
a close fit to a rotation curve is consistent with an idea but doesn't prove it, then four cards: galaxy clusters, the
Bullet Cluster, the cosmic microwave background and the radial acceleration relation, each with a tag for the idea it
points to and two short lines, "Seen:" (the observation, with its source) and "Why it matters:". The timeline's
evidence links say "Wider evidence: …", and the comparison table's "Best evidence" cell links to the page. Two "Still
open" cards follow under the heading "Still open: each idea's unsolved problem" (`#evOpen`; shown, not folded, since 9
Dec 2026, so both ideas' weak points are always visible): no confirmed dark matter particle (including the single LZ
candidate event of September 2026, a 2.6σ preprint, arXiv:2609.02823) and MOND beyond galaxies.

Both "Show the maths" fold-outs work through the rearranging steps one line at a time (9 Dec 2026).
The halo's: centripetal force = gravity with the shell theorem, rearranged to v = √(GM(r)/r) (the
star's mass cancels); visible matter alone gives v ∝ 1/√r; rearranged for M(r) = v²r/G ∝ r, a flat
curve needs ΔM/Δr = 4πr²ρ constant, so ρ ∝ 1/r²; the NFW density and its two limits (1/r inside r_s,
1/r³ far outside, about 1/r² near r_s; halo speed peaks near 2.2 r_s). MOND's: g = v²/r and g_N = GM/r²,
the strong and weak rules, then the weak rule with g_N put in, multiplied by r and squared to give
v⁴ = GMa₀. The full interpolating formula (the RAR function, McGaugh, Lelli & Schombert 2016) appears only
in Method, with a "Why this formula?" fold-out and a small table of plain MOND's χ²ᵣ for each galaxy
with the standard and RAR formulas (generated by `mond_formula_table`), and a line that the RAR formula
was itself fitted to SPARC data, while the halo is fitted per galaxy.

Every equation on the site is written in LaTeX in the generator (`\( \)` inline, `\[ \]` on a line
of its own) and typeset by KaTeX 0.16.11 (jsDelivr; stylesheet in the head, `katex.min.js` and its
auto-render deferred after Plotly) once the page has loaded (9 Dec 2026; it replaced hand-written
MathML, which only covered the displayed equations). KaTeX's own error display is off
(`throwOnError:false`), so a typo shows the LaTeX in red instead of breaking the page. Live numbers stay
outside the LaTeX: Method's visible-matter formula uses Υ_disk and Υ_bulge, and the values in use
(`#methodDisk`, `#methodBulge`, `#methodMlSource`) are plain text under it. Don't put LaTeX in text that
a script rewrites, since auto-render runs only once. Every maths section opens with a small "Key:" box
(`.eq-key`, 9 Dec 2026, Will's request) naming each symbol it uses, so no letter appears unexplained;
symbols that appear only once are defined in the sentence instead.

Method & sources shows one tab at a time (10 Dec 2026, Will's request: less text on screen and more structure). The
tab row (`.method-flow`, `role="tablist"`) has the five steps (Measure, Weigh, Explain, Score, Animate, joined by
arrows) and two more, "Leaves out" and "Sources"; arrow keys, Home and End move along it, and every tab ends with a
"Next: …" button to the following one (`.ms-next`, added by the Method tabs script). A #link into a closed tab (such
as `#aicFold` or `#mScore`) opens that tab first (`followHash`). On phones the tabs sit two to a row without their
one-line summaries. Each step card has a number, a title and a one-line summary, then the plain explanation on the
left and the maths on the right (stacked at 900 px or narrower), with deeper detail in fold-outs: 1, SPARC's data and
the tilt correction; 2, the visible-matter formula (live M/L values, and the sandbox's own formula in the sandbox;
`visiblePreset`, `visibleCustom`); 3, the two answers side by side, the NFW halo (purple) and MOND (orange); 4, χ²,
χ²ᵣ, k, the verdict cut-offs, "Two scores, two jobs" (χ²ᵣ = how close, the fit badge; AIC = who wins, the Scorecard), the AIC and P formulas with a
worked example generated from the default galaxy's best fits (`aic_example_html`), "How AIC works", "Best realistic fits": the points rule and a table of
each input's usual value, spread and walls (written by the generator from the fit constants), with a "Where the rules
come from" fold that also says why points replaced hard limits and "What the small ± numbers mean", then the "Before drawing
conclusions" cards (A fair test; Only realistic values; Why MOND often scores badly here); 5, test stars and
velocity-Verlet. "Leaves out" is the "What this model leaves out" card, listing the main simplifications, including
what is drawn but not calculated. "Sources" is a Harvard reference list of every source cited on the site, each linked
by DOI (checked against Crossref on 14 Nov 2026), and a "Check the numbers yourself" box with the CSV export button.

Rotation-curve axis: for a preset galaxy the radius axis starts at its first
measured radius (no model is drawn inside it), padded by 1.2% of the span
(`CURVE_X_PAD_FRACTION`), so the curves hug the y axis; the sandbox axis runs
from 0.

Rotation-curve readout: hovering over the graph (or, on a touch screen, tapping
it or sliding a finger along it) shows a box with the speeds at the nearest
measured SPARC radius. The box, guide line and dots glide smoothly between radii,
but the numbers are always the values at a real data point, never interpolated.
On touch screens the readout stays until you tap outside the graph and updates
live as the sliders move. Touch screens also get larger slider thumbs, tap-to-open
"?" tips and a two-column legend on narrow screens.

"Before" line: while a halo or sandbox anatomy slider is moved, and for 4 s after
it is let go (`CURVE_GHOST_HOLD_MS`), a faint wide band labelled "before" stays
where the line it changes was: the cyan visible-matter line for the anatomy
sliders, the orange total for the halo sliders. The speed axis keeps room for it.
It fades in over 0.3 s and out over 0.9 s.
Changing galaxy, galaxy source or gravity model clears it at once. It is a visual aid only.

## Test your knowledge (quiz page)

Between The wider evidence and Method (that page's Next button leads to it; its own leads to Method). One card
(`#quizBox`) with three views: an intro (an emblem of two stars orbiting at the same speed, a flat rotation
curve in miniature, inside a faint halo; visual only), one question at a time, and the results.

- **15 questions in the site's story order**, 12 multiple choice and 3 written (9 Dec 2026: Will picked each one
  from a longer list and set the difficulty, so they test understanding of the site, not recall): the curve shape
  telescopes measured (four mini graphs as the answers, one that drops where the stars end); what the homepage
  figure's dashed line shows; what the homepage galaxy's "Visible matter only" switch changes; *written:* why fast
  outer orbits suggest something is missing; where MOND's boost matters most; what a heavier halo, a bigger scale
  radius, a heavier bulge (custom galaxy builder) and a higher mass-to-light ratio each do to the curve;
  *written:* how a halo and MOND each add the extra pull; why MOND's one constant makes it easier to prove wrong;
  the fairest conclusion when a better fit has more tuned values; why the Scorecard penalises tuned values (AIC);
  whether LZ's 2.6σ event means dark matter has been found; and *written:* why dark matter is thought to be a new
  particle rather than dim ordinary matter. Wrong answers are near-misses (a half-truth, the right idea for the
  wrong reason, a familiar misconception), each ruled out in the reason. Option lengths are kept similar so the
  right answer isn't given away by being the longest.
- **Answering** (9 Dec 2026, Will's request): options are numbered 1–4. A pick can be changed freely until
  "Check answer"; then it shows green for right, red for wrong (with the right one shown), a short reason with
  its source, and a link to the section that explains it, and that question is settled. A written question has a
  text box; "Show a model answer" then shows a model answer and its three key points (gold panel). A starting-score
  run has no check, so any answer can be changed until the results. Back and Next move between questions (Next is
  greyed until something is answered and only goes past an answered question); the progress dot of the current
  question glows. Keys: 1–4 pick, Enter or → checks then moves on, ← goes back (on this page only, never while
  typing). Options are shuffled on every attempt (in the code the first option is the right one).
- **Scoring**: the score counts the 12 multiple-choice questions only, and the results say so; written answers
  are marked by hand in Quiz responses (below).
- **Before and after** (3 Dec 2026, Will's request, so the quiz measures what a visitor learned). The homepage has a
  "Test yourself first" link under the abstract (`.quiz-first`), which opens the Quiz and starts a starting-score
  run. The intro offers "Set my starting score" or "Skip to the quiz with answers". A starting-score run shows no
  answers or reasons (picked answers turn blue, progress dots plain blue) and ends with "Score to beat: N out of 12"
  and "Start exploring", without the review list, so the same questions can be taken again after exploring.
  The score to beat is kept in sessionStorage (`galaxySimQuizBefore`, this tab only) and shown on the homepage
  link, in the intro (gold pill) and as a small gold badge on the Quiz menu entry (hidden on phones). Returning to
  the Quiz page then offers "Beat my score": a normal run with answers, whose results show "Before exploring N → Now
  M" with the change (green up, red down), a sentence saying by how much, and the score to beat as a thin gold
  inner arc in the ring. "New visitor? Clear the score to beat" (intro and results) resets it, for user testing on
  one computer.
- Results: a ring that fills to the score, a title from four bands by share right (Perfect orbit all, Stable orbit
  70% or more, Wobbly orbit 40% or more, Drifting off below), every multiple-choice question marked right or wrong
  with a "Revisit" link for the misses, written ones marked ✎ with a link, and Try again. A perfect score sends a
  few sparks out of the ring (visual only).
- **Saved attempts and Quiz responses** (9 Dec 2026, Will's request, for user testing). The intro has an optional
  first-name box and says answers are saved only in this browser. Each finished attempt (before or after) is saved
  in localStorage (`galaxySimQuizPeople`) under Person 1, Person 2… with the name if given; the tab remembers who is
  answering (`galaxySimQuizPerson`, sessionStorage) and "New visitor?" starts the next person. Settings → Quiz
  responses → password `EPQ` opens a marking screen (`#quizAdmin`): each person with Delete, each attempt with its
  multiple-choice score and picks, and each written answer with its mark scheme and model answer and 0–3 mark
  buttons (saved as clicked); "Copy all as text" copies everything for the report. Only attempts taken in that
  browser appear. The password is in the page's code, so it keeps testers out, nothing more.
- **Copy my result** (8 Dec 2026, for user testing): on a result with answers, a button copies the scores as plain
  text: the before and after scores with the change, then each question's short title with ✓ or ✗ before → after,
  so a tester can paste them into feedback. Nothing is sent anywhere; the note under the button says so. If the
  browser blocks the clipboard, the text appears in a box, already selected, with how to copy it.
- Reduced motion or lite visuals turn off the orbiting, entrance, pop/shake and count-up animations. The quiz
  needs neither Plotly nor Three.js, so it stays available when they fail to load.

