# N Body Lab

[![Eclipse check](https://github.com/rlukkoor/nbody-lab/actions/workflows/eclipse-check.yml/badge.svg)](https://github.com/rlukkoor/nbody-lab/actions/workflows/eclipse-check.yml)

**Live:** [nbody-lab.lunar-lab.workers.dev](https://nbody-lab.lunar-lab.workers.dev/)

An N body ephemeris engine written from scratch in plain JavaScript, and an interactive lab that shows what it can do and proves it is right. The engine integrates the Solar System from JPL's own starting positions and is checked against JPL's ephemeris and against NASA's catalog of five thousand years of eclipses. It runs in the browser or in Node, with no dependencies and no build step.

The engine runs two of the atlases in a family of sixteen space sites, listed at the bottom.

## How it fits together

![Architecture](docs/architecture.svg)

The engine is one file, `nbody.js`, and this repository holds the master copy. It starts the Solar System from JPL's DE421 positions at J2000 and integrates forward and back from there; comets, asteroids, spacecraft and exoplanet systems go in the same way, from their measured orbits.

The atlases never block on it. Each runs the engine in a background worker through a small service file: `nbody-atlas.js` fits the planets with Chebyshev polynomials (the way JPL packages its own ephemerides) and moves comets and asteroids as test particles, `nbody-spacecraft.js` rebuilds real spacecraft trajectories, and `nbody-exo.js` does the exoplanet work. `sync-engine.sh` copies `nbody.js` from here into each site that runs it, so every copy is the same version.

The Eclipse Explorer is the odd one out: it doesn't run the engine at all. It shows NASA's Five Millennium Canon as it is, and that same canon is what the engine is checked against. The eclipse check finds every eclipse from 1600 to 2400 with the engine's own Sun, Earth and Moon and compares the times and geometry, on every push. So the Explorer is the record, and the badge at the top says how well the engine reproduces it.

## How accurate it is

Two independent checks, both run from JPL's DE421 state at J2000:

| Check | Result |
|---|---|
| Moon against JPL DE421, 2000 to 2100 | within 79 km (Earth within 11 km) |
| Eclipses against NASA's Five Millennium Canon, 1980 to 2030 | times within 2 minutes, gamma within 0.0003 Earth radii |
| Eclipses, 1900 to 2100 | times within about 4 minutes |
| Eclipses, 1600 to 2400 (3,883 of them) | median 3 minutes |

The eclipse comparison finds the instant the engine's Moon throws its shadow closest to Earth's center (or, for a lunar eclipse, passes closest to Earth's shadow) and compares it with the canon's time of greatest eclipse. It is also how two missing forces were found. Without Earth's equatorial bulge (J2) acting on the Moon, eclipse times drifted about 20 seconds a year; without the tides that slowly push the Moon outward, the two ends of the 800 year range disagreed in the same direction. The engine now models both, which took the Moon's error against JPL over a century from 2,125 km to 79 km.

## The lab

| Tab | What it shows |
|---|---|
| **Simulator** | The Solar System or TRAPPIST-1, with a choice of integrator and step. Each body's current orbit is drawn as a faint guide under the trail the integration leaves. A duel runs integrators side by side, and a conservation panel tracks energy and angular momentum against a band showing the range the energy error kept to early in the run, so you can watch a non symplectic method leak energy while a symplectic one holds steady. |
| **JPL check** | Integrates from J2000 and compares every planet, Pluto and the Moon with JPL DE421 every 30 days, out to 2100 and back to 1900. Mercury's perihelion precession is measured too, with and without general relativity (the 43 arcseconds per century that confirmed Einstein). |
| **Lagrange points** | The circular restricted three body problem for Sun and Jupiter, Sun and Earth, Earth and Moon, and Saturn and Titan: the five Lagrange points, and tadpole and horseshoe orbits traced in the turning frame, with the Jacobi constant tracked as a check. |
| **Asteroid belt** | A swarm of test particles under Jupiter's pull, run in background workers, opening the Kirkwood gaps at Jupiter's resonances. |
| **Launch windows** | Porkchop plots from Lambert's problem: the cheapest days to fly from Earth to each planet. |

## The engine

`nbody.js` is one file, version 1.0.0, the same file in the lab and in both atlases. In the browser it defines `window.NBody`; in Node it is a module.

- **Integrators:** classic Runge Kutta (rk4), leapfrog, Yoshida 4th order (symplectic), and adaptive Dormand Prince 5(4) (dopri5)
- **Physics:** direct summation gravity between every pair of bodies, the Sun's post Newtonian (relativity) correction, Earth's J2 acting on the Moon, and the Moon's tidal slowing
- **Systems:** the Solar System from JPL DE421 (Earth and Moon as separate bodies) or from JPL's mean elements, TRAPPIST-1, and exoplanet systems from measured elements, including circumbinary planets and orbits tilted on the sky
- **Tools:** Kepler and universal variable propagation, Lambert's problem, patched conic trajectories and flybys, the restricted three body problem, sky events (oppositions, conjunctions, transits of Mercury and Venus, elongations), resonance and Laplace relation analysis, massless test particles among the planets (how the Solar System Atlas moves its comets and asteroids), transit timing, radial velocity curves, stability tests, and Chebyshev fitting for compact ephemerides

```js
// Node (or drop <script src="nbody.js"></script> into a page and use window.NBody)
const NBody = require('./nbody.js');

const sys = NBody.buildSolarSystem();                      // JPL DE421 at J2000, relativity, J2 and tides on
const integ = NBody.createIntegrator('dopri5', { rtol: 1e-12 });
integ.advanceTo(sys, NBody.J2000 + 3652.5);                // ten years on

const mars = sys.index('mars');
const helio = [0, 1, 2].map((c) => sys.pos[3 * mars + c] - sys.pos[c]);   // AU, ecliptic J2000, from the Sun
console.log(NBody.formatJd(sys.t), helio);                 // 1 Jan 2010 [ -0.72967, 1.45429, 0.04839 ]
```

Units are AU, days and GM in AU³/day², in the ecliptic J2000 frame with the origin at the Solar System's barycenter.

## Running the test

```
node --test tests/eclipses.test.js
```

About 30 seconds. It checks the engine against all 3,883 eclipses in NASA's canon from 1600 to 2400 and fails if the timing or geometry gets worse in any of three windows, if the Moon starts drifting around J2000 (a sign J2 broke), or if the two ends stop balancing (a sign the tides broke). GitHub runs it on every push; the badge at the top shows the result. Add `--csv eclipse-check.csv` to save every eclipse's differences.

## Running the lab locally

The lab is static files. Serve the folder (workers need http, not `file://`):

```
python3 -m http.server 8000
```

and open http://localhost:8000. Pushes to `main` deploy to Cloudflare automatically (see `wrangler.toml`).

## The atlas family

Sixteen sites, linked to each other through a shared Space atlases menu (one file, `site-links.js`, kept in the Solar System Atlas; the menu scrolls when it's taller than the window). The engine runs the lab, the Solar System Atlas and the Exoplanet Atlas; the others share data and deep links with them.

### The engine

**[N Body Lab](https://nbody-lab.lunar-lab.workers.dev/)**
This repository: the engine's showroom and test bench, described above. The engine file here is the master copy the other sites use.

### Our Solar System

**[Solar System Atlas](https://solarsystem-atlas.pages.dev/)**
The Sun, the 8 planets and their 456 moons, 5 dwarf planets, comets, centaurs, asteroids and Trojans, with the engine computing their positions from 1600 to 2400. Moon system close ups from Mercury to Pluto follow real spacecraft from JPL Horizons, and show the moons' shadows crossing Jupiter, Phobos's shadow on Mars and Pluto and Charon's mutual events. There are also views for sky events, launch windows, resonances, co-orbitals, tidal migration, seasons and "what if" scenarios, an eclipse view that explains why eclipses happen (playing each month and slowing down as the Moon crosses the shadow), and live data from NASA's Deep Space Network. A Heliosphere button zooms the map out past the Kuiper Belt to the edge of the Sun's wind: the termination shock, the heliopause and the bow wave (shapes modeled on what the Voyagers measured, the nose facing the interstellar wind), with Voyager 1's and 2's paths, where they are now, and where they crossed each boundary; in the 3D fullscreen map it's a wireframe bubble at true scale. A Flybys menu lists the asteroids and comets about to pass Earth, from JPL's close-approach data, and puts any of them on the map with the engine following its pass. Comets grow their tails as they near the Sun: a straight ion tail pointing away from it and a curved dust tail lagging behind, with their brightness from the standard comet magnitude law. A Size Lineup puts the planets, dwarf planets and all 182 moons with measured sizes side by side at one true scale, each drawn as its close up draws it (Saturn with its rings), sorted or colored by mass, density, distance, orbit or discovery, and any of them can be spun to see its far side. Any lineup can be shared as a link. A Sky view stands you on any planet, the Moon or one of ten big moons, at a landing site or any latitude and longitude, and draws the sky overhead as an all-sky dome or toward the horizon: the Sun, planets and moons with their phases (Saturn with its rings, which arch across the sky from Saturn itself), 2,300 stars and the constellations, and a sky colored by the Sun's height and the air. Time runs forward or back by the hour or the sol, with what's up, what rises and what sets. On Earth it also gives the clock time at that spot, from a quarter degree map of the world's time zones, daylight saving included. An analemma toggle traces the Sun at the same time every sol for a year (Earth's figure eight, Mars's teardrop), with how far the Sun runs ahead of or behind the clock. A Retrograde loops tab draws any planet's path among the stars as seen from the chosen world, the stationary points and the middle of the loop, beside the view from above with the sight lines that make it. Earth's close up marks the Lagrange points (the Sun Earth L1 and L2 and the Earth Moon L1 to L5) with a zoom that turns with the Earth so the loops of SOHO, JWST, Gaia, Euclid and the rest show, and the Moon's close up draws the near rectilinear halo orbit planned for NASA's Gateway station, worked out in the Earth Moon three body problem, next to CAPSTONE's real path on it. Every spacecraft with flybys has a speed around the Sun chart: each gravity assist shows as a step, with the speed gained or lost at each planet and the Sun's escape speed it may cross. Hill sphere and Roche limit toggles in the moon system close ups show how far each world's gravity reaches and how close a moon can come before tides tear it apart; the Hill spheres also show on the map and, true to scale, in its 3D view. Five guided tours tell stories across all these views, a stop at a time: Voyager 2's Grand Tour from launch to interstellar space, the skies of other worlds (Apollo 11's landing, a blue sunset on Mars, Jupiter over Io, night under Saturn's rings), why the sky moves (seasons, analemmas, retrograde loops, eclipses, launch windows), comets and close calls from Halley to 3I/ATLAS and Apophis, and the orbiters and landers from MESSENGER to New Horizons. Any stop can be shared as a link.

**[Orbital Traffic](https://orbital-traffic.pages.dev/)**
Every tracked satellite and the four big debris clouds (Fengyun-1C, Cosmos 2251, Iridium 33 and Cosmos 1408), live on a 3D globe and a flat map. Positions come from CelesTrak's published orbits, run through SGP4 in the browser. It predicts passes over your location, with when each one is visible and how bright it gets, keeps the next visible passes of the ISS and Tiangong beside the globe, looks for close approaches to any object, tells each debris cloud's story, and shows the crowded orbital shells and seventy years of the catalog's history, down to the latest re-entries. Satellites the Solar System Atlas and the Mission Archive mention link straight to their live positions.

**[Space Mission Archive](https://space-mission-archive.pages.dev/)**
760 crewed and uncrewed missions, from Sputnik to Artemis and the ones still planned, each with its launch details, crew, a trajectory sketch and its patch where there is one. An outcome filter picks out the ones that flew, failed, are still flying or are still planned. Beyond the catalog there are views of every astronaut and cosmonaut, every rocket that has carried people drawn to scale beside its family tree, a timeline chart with every mission as a dot, spacewalks, launch sites on a map, records, side by side comparisons and the connections between crews. Missions link into the Solar System Atlas and Orbital Traffic, and a link to the ISS or Tiangong opens whichever crew is aboard on that date.

**[Eclipse Explorer](https://eclipse-explorer-d9w.pages.dev/)**
Every solar and lunar eclipse from 2000 BC to AD 3000, nearly 24,000 of them, from NASA's Five Millennium Canon. A 3D globe turns under the Moon's shadow with day and night, drawing the path of totality and the partial zone from the canon's Besselian elements, with local times and coverage for any place on Earth, and a picture of the Sun or Moon as it looks from that place, with the Moon crossing the Sun (or the Moon passing through Earth's shadow) as the clock runs. It also has famous eclipses by name, Saros, Exeligmos and Inex families, the Saros and Inex panorama, eclipse seasons and tetrads, and countdowns to the next eclipses visible from your location.

**[Mars Rover Traverse Map](https://mars-rovers.pages.dev/)**
The route of every rover on Mars, from Sojourner to Perseverance and Zhurong, sol by sol, on a 3D Martian globe (Viking color or MOLA elevation) and on orbital pictures of the ground from CTX and HiRISE. A slider and play button follow each rover with the date on Earth, an elevation profile shows its climbs, and the places it stopped are marked with what it found there. The landers, from Viking to InSight, are marked too, and the Solar System Atlas's Mars close up links to each one. The ground maps name the craters and other features around each route, from the Nomenclature Atlas. Curiosity's and Perseverance's routes update themselves once a week; Zhurong's covers the first 60 sols, the stretch published as data.

**[Moon Rover Traverse Map](https://moon-rovers.pages.dev/)**
The routes of every rover and moon buggy on the Moon: Lunokhod 1 and 2, the Apollo 15, 16 and 17 Lunar Roving Vehicles, Yutu, Yutu-2 and Pragyan, mapped from the tracks LRO's camera found. A 3D globe (LRO's pictures or LOLA elevation) shows every landing site from Luna 9 to Blue Ghost 1, and each route plays back by distance driven, the Apollo ones split into their three drives with their geology stations named. Near the routes the ground is drawn from LRO's Narrow Angle Camera mosaics, down to half a meter a pixel. The craters and other named features around each route are labeled, from the Nomenclature Atlas.

**[Planetary Nomenclature Atlas](https://planetary-nomenclature.pages.dev/)**
Every name the IAU has approved on the Moon, Mars, Mercury, Venus, Ceres, Vesta, Pluto, Charon and the moons of Mars, Jupiter, Saturn, Uranus and Neptune, from the Gazetteer of Planetary Nomenclature, on a 3D globe of each world. Search by name or by who or what a feature is named after: each origin is read for its namesake's culture or nation, field and kind (a person, a myth, a place, a word), so "Babylonian" finds Ganymede's gods and heroes and "poet" finds Mercury's writers. A Themes view lists each world's naming rules, and a Numbers view compares the worlds: what their names honor, which cultures, how many women (all of Venus, almost), and when the names were approved. Features near a rover's route link to the rover maps.

**[Delta-v Subway Map](https://delta-v-map.pages.dev/)**
What it costs to get anywhere in the solar system, drawn as a transit map: every planet, the big moons and Ceres and Pluto, from the surface up through low orbit and capture to the Sun's line of transfers between the planets, plus geostationary orbit, Sun Earth L2 and the Gateway's halo orbit around the Moon. Every number is worked out on the page from the worlds' masses and orbits (Hohmann transfers, burns made low for the Oberth effect). Pick two stations, or click them, and it finds the cheapest route and lists every burn; toggles use the air (aerocapture, heat shields and parachutes) where there is some and Juno's and Cassini's gravity assists, a slider adds spare, and the rocket equation shows how much of a ship has to be propellant with each kind of engine. Every route also gives its trip time and how often its launch windows come around. Each world's info window in the Solar System Atlas links to its trip from Earth.

**[Meteors and Impacts](https://meteors-impacts.pages.dev/)**
The small stuff that hits us, in five views. Meteor showers: 38 of them on a calendar, with each one's parent comet or asteroid, its radiant, and when and how well it shows from your location tonight. Fireballs: every one U.S. Government sensors have reported to NASA JPL, on a world map and charted by year and energy. Craters: the 189 confirmed impact structures of the Earth Impact Database on a map, sortable by size and age, each one ready to try in the calculator. The impact calculator works out what an asteroid or comet of any size, speed, angle and makeup does (an airburst or a crater, the fireball, the blast and the earthquake, and how far each reaches) from Collins, Melosh and Marcus's Earth Impact Effects model, with Chelyabinsk, Tunguska and Chicxulub as presets. Planetary defense covers DART and Hera, the Torino and Palermo scales, Apophis, NEO Surveyor, JPL's Sentry risk list and the asteroids passing Earth in the next two months. The data refreshes itself at most once a day when the site is deployed (`tools/build_data.py`), and the maps use CARTO's dark basemap with a key read at deploy time.

### The stars

**[Constellation Atlas](https://constellation-atlas.pages.dev/)**
All 88 constellations the International Astronomical Union recognizes, with their official boundaries (rebuilt from the IAU's 1875 corners, curved where they should be near the poles), stick figures, asterisms and brightest stars, on an equirectangular chart and polar stereographic charts of each hemisphere; the polar charts show your own horizon right now and which month each hour is overhead at midnight. There is also a Tonight's Sky chart, a catalog of every constellation and its stars, and a Deep Sky guide to all 110 Messier and 109 Caldwell objects: each card gives its distance, true size and what you'd see by eye, in binoculars and in small and large telescopes, and the list sorts and filters by type, brightness and what's up right now. A sky culture menu swaps the IAU figures for other peoples' skies (Chinese, al-Sufi's Arabic, Indian, Hawaiian star lines, the Boorong of Australia and more, from Stellarium's sky culture files), and a Bortle setting tells the Deep Sky cards how dark your sky is. The catalog includes the nearest stars and the biggest known ones, like VY Canis Majoris, UY Scuti, Stephenson 2 DFK 1 and NML Cygni. Stars with known planets link to the Exoplanet Atlas, and stars open in the Stellar Flythrough to fly to.

**[Stellar Flythrough](https://stellar-flythrough.pages.dev/)**
The solar neighborhood in 3D: 379,383 stars within 100 parsecs from Gaia's fourth data release (December 2026), drawn on the GPU. It starts at the Sun with the constellations exactly as the Constellation Atlas draws them, so as you fly away you watch them pull apart. You can fly to exoplanet hosts, orbit any star, and run time forward or back to see the stars drift; motion arrows (key M) show where the nearby stars will be in 10,000 years. Guided tours fly from stop to stop with a note at each (our nearest neighbors, Orion in depth, stars with planets, bright and far, figures that fall apart), and the other sites link straight to any star by number or name. Stand at any star to see its sky: where the Sun is and how bright, the brightest stars there, and which constellations hold up or fall apart. A radio bubble shows how far our broadcasts have reached since 1920, with the Arecibo message on its way to M13.

**[Exoplanet Atlas](https://exoplanet-map.pages.dev/)**
210 star systems and 342 planets, from TRAPPIST-1's resonant chain to circumbinary planets, pulsar planets and nested multiple stars like Castor, Algol, Mizar and Alcor, Polaris and Rigel. Each system has its orbits, with every planet sized by its radius and colored by how warm it is, and its habitable zone with the optimistic edges fading out, plus lab pages run by the engine in the background: transit light curves, radial velocity, transit timing variations, long term stability, resonances and planetary lineups. 123 systems with measured orbital tilts open in 3D, and planets with atmospheres show their scale height: how fast the air thins, and how much it adds to the transit. Parameters come from published papers and the NASA Exoplanet Archive.

**[Life of Stars](https://life-of-stars.pages.dev/)**
An interactive Hertzsprung Russell diagram. Pick a mass from 0.1 to 100 suns (and how metal rich the star is) and watch it age: along the main sequence, out to the giant branches, and down to a white dwarf, or off the diagram as a neutron star or black hole. Each phase lists how long it lasts, and the page says how the star ends and how much gas it gives back. The tracks are worked out in the browser by SSE, the single star evolution formulae of Hurley, Pols and Tout, ported to JavaScript and checked against AMUSE. The Constellation Atlas's 2,755 stars with known distances sit on the diagram, placed by spectral type, color and true brightness (Betelgeuse, Sirius B and Eta Carinae included); click one to see the mass and age of the model star closest to it and evolve a star like it. A second star can evolve alongside on the same clock, to see which dies first and what each becomes. Real pairs (Sirius, Procyon, Alpha Centauri, Capella, Spica and Algol) load both partners from birth, with the clock opening at the pair's age today, and the Sun's eight planets can be set around any star to see which get swallowed as it swells, which drift outward as it loses mass, and which are flung loose by a supernova. A size comparison sets any two stars side by side, the Sun by default, with planets' orbits around the giants and a magnified view of white dwarfs, neutron stars and black holes.

### Beyond the Milky Way

**[Galaxy Neighborhood](https://galaxy-neighborhood.pages.dev/)**
Every galaxy within about 100 million light-years, 8,709 of them, in 3D with the best distance known for each. It opens on a model of the Milky Way with the Stellar Flythrough's 100 parsec bubble marked around the Sun, then zooms out in steps through the Local Group, the nearby groups and the Virgo Cluster. Galaxies are colored by type or by group, and the famous ones link to their Deep Sky cards in the Constellation Atlas. A distance ladder toggle shows how each galaxy's distance was measured, from geometry and Cepheids up to supernovae and redshifts, with its own rung lit on its card, its uncertainty drawn as a bar along the line of sight, and the galaxies colorable by method. Four guided tours fly from stop to stop with a note at each, from the Milky Way's nebulae and clusters through the Local Group and the nearby groups out to the Virgo and Fornax clusters. Search for a star, a constellation or a cluster and it shows where that sits in the Milky Way relative to the Sun (constellations as 3D stick figures), and a time bar plays the Sun's orbit around the galaxy, from its birth 4.6 billion years ago to five billion years ahead. A Sun up close view zooms all the way in to show the eight planets riding along with it, each tracing a spiral through the galaxy as the Sun moves, with the speed adjustable from at rest to true. The galaxies move with it: about 60 Local Group galaxies with measured 3D motions follow worked out orbits (Andromeda's approach included), and everything farther out follows the expansion of the universe. The Constellation Atlas's clusters, nebulae and black holes are placed in 3D too, from Sagittarius A* at the center to TON 618 far beyond. So are places the atlas doesn't list, like the Dragonfish Nebula, Westerlund 1, Cassiopeia A, Cygnus X-1 and the Great Attractor, and the shapes too big to be points: the Local Bubble, the Radcliffe Wave, the old Gould Belt, the Fermi bubbles, the Sagittarius and Magellanic streams and the Local Void. Every card says when the light we see left and what was happening on Earth then, and rings can mark those moments across the map. An Andromeda collision view plays the next 10 billion years as two disks of test stars in each other's pull, with Andromeda's uncertain sideways speed as a choice: slow, and the two merge; fast, and they miss. Past 100 million light-years it hands over to the Cosmic Web.

**[Cosmic Web](https://cosmic-web-eyz.pages.dev/)**
The universe past the Galaxy Neighborhood, with the same look and controls. 43,500 galaxies from the 2MASS Redshift Survey, out to about 2 billion light-years, show the walls, filaments and voids, with 17 clusters placed where their galaxies crowd together, the superclusters (Laniakea and the Great Attractor, Virgo, Hydra Centaurus, Perseus Pisces, Shapley, Horologium Reticulum), the CfA2 and Sloan Great Walls, and the Local, Boötes and Eridanus voids, each card naming its source. The Local Group is there too, for zooming right in: the Magellanic Clouds, Andromeda, Triangulum and their companions. Far beyond the survey, quasars, colliding clusters and the record galaxies (GN-z11, JADES-GS-z14-0, MoM-z14) and the lensed star Earendel are placed by their redshifts, and the whole map sits inside the cosmic microwave background, 46 billion light-years out, which you can fly outside of. Every card gives the constellation it lies in, and distances can show where things are now or how long their light took. Three guided tours go from our supercluster to the edge. The oldest light view lays out Planck's map of the CMB, with or without our own motion through it, and the expanding universe view turns any redshift into the age and distances that go with it, charts the universe's size over time, and lets you change its ingredients to see universes that recollapse or never had a Big Bang.

## Data and credits

- Positions: JPL DE421 (initial state at J2000 and the reference ephemeris, 1900 to 2100)
- Eclipses: Fred Espenak and Jean Meeus, *Five Millennium Canon of Solar Eclipses* and *Five Millennium Catalog of Lunar Eclipses*. Eclipse Predictions by Fred Espenak, NASA's GSFC
- Planet mean elements: E. M. Standish, JPL
- Spacecraft paths and Saturn's moons in the Solar System Atlas: JPL Horizons
- Satellites in Orbital Traffic: CelesTrak's orbital elements, propagated with satellite.js (SGP4); brightness from standard magnitudes as satellite observers list them
- Delta-v Subway Map: masses and sizes from JPL's planetary and satellite ephemerides; launch losses from typical rockets for Earth and estimates elsewhere; gravity assist launches from Juno's and Cassini's published mission designs
- Close approaches in the Solar System Atlas: JPL's Center for Near Earth Object Studies (CNEOS) and the Small-Body Database
- Time zones in the Sky view: timezonefinder (OpenStreetMap time zone boundaries)
- The Solar System Atlas's Sky view: rotation and poles from the IAU Working Group on Cartographic Coordinates and Rotational Elements; Earth's precession (IAU 1976) and sidereal time (IAU 1982); stars from Hipparcos and Gaia
- Stars in the Stellar Flythrough: ESA/Gaia/DPAC, Gaia Data Release 4
- Constellation boundaries: the International Astronomical Union
- Deep sky objects: OpenNGC (Mattia Verga), with Messier and Caldwell distances from Wikipedia's lists
- Stellar evolution in Life of Stars: SSE, Hurley, Pols & Tout (2000, MNRAS 315, 543), from Jarrod Hurley's Fortran as distributed with AMUSE; bolometric corrections from Torres (2010) and Pecaut & Mamajek (2013); white dwarf values for Sirius B and Procyon B from Joyce et al. (2018) and Bond et al. (2015)
- Mars rover routes: NASA/JPL-Caltech MMGIS waypoints (Curiosity, Perseverance), the PDS Geosciences Node's MER Analyst's Notebook (Spirit, Opportunity), Mars Pathfinder rover uplink logs in the PDS (Sojourner), and Ding et al. (2022, Nature Geoscience 15, 171) for Zhurong; imagery from NASA Mars Trek (Viking, MOLA) and Esri's OnMars services (CTX, HiRISE)
- Moon rover routes: NASA/GSFC/Arizona State University (LROC) traverse maps; the Apollo stations, and Yutu's and Pragyan's routes digitized from Wan et al. (2014) and Vadawale et al. (2024), from the Orrery project (MIT); imagery from NASA Moon Trek (LRO WAC, LOLA) and the LROC NAC controlled mosaics (Klem et al. 2014)
- Planetary names: the IAU Working Group for Planetary System Nomenclature's Gazetteer of Planetary Nomenclature (USGS Astrogeology Science Center); globes from NASA Moon Trek and Mars Trek and USGS Astrogeology's planetary map server (MESSENGER, Magellan, Galileo, Voyager, Cassini, Dawn, New Horizons and Viking mosaics)
- Meteors and Impacts: meteor showers from the IAU Meteor Data Center and the IMO's working list; fireballs from NASA JPL CNEOS; craters from the Earth Impact Database (PASSC, University of New Brunswick); impact effects from Collins, Melosh & Marcus (2005); risk and close approaches from JPL's Sentry and SBDB Close Approach APIs; basemap © CARTO and OpenStreetMap contributors
- Other sky cultures in the Constellation Atlas: Stellarium's sky culture files (CC BY-SA 4.0, al-Sufi's CC BY-ND 4.0), with star positions from the HYG database
- Cosmic Web: the 2MASS Redshift Survey (Huchra et al. 2012) with distances from the NANOGrav catalog (Arzoumanian et al. 2021) and names from Mingarelli et al. (2017); the CMB from Planck's 2015 Commander map (ESA and the Planck Collaboration); cosmology from Planck 2018; constellation boundaries from Roman (1987)
- Galaxies: the 50 Mpc Galaxy Catalog (Ohlson et al. 2024) and the Updated Nearby Galaxy Catalog (Karachentsev et al. 2013); galaxy motions from the Local Volume Database (Pace 2024); star cluster distances from the Unified Cluster Catalogue (Perren et al. 2023)
