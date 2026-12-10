# Esoteric cosmology simulations: register, specifications, protocol

Status: programme document for the ES track (ES-01..ES-17). This track is a
hypothesis-generation and model-testing side programme. Nothing in it is an
assumption of the core model, and a reproduced creation motif is not evidence
that the corresponding account occurred. Results are classified as
**mathematical**, **physical** or **illustrative**.

## 1. Source-and-concept register

The right-hand column is a modern translation, not a claim about the text:
section 3.2 records what the textual scholarship says, and why every physics
reading in this programme is a construction imposed from outside.

| Tradition | Primary texts | Concepts | Mathematical translation |
|---|---|---|---|
| Kabbalah | *Sefer Yetzirah*; *Bahir*; *Zohar* (Bereshit); Luria, *Etz Hayim* | *Ein Sof*; *tzimtzum*; *reshimu*; *kav*; ten *sefirot*; *kelim*; *shevirat ha-kelim*; *tikkun* | unbounded state; constraint-driven symmetry breaking; residue field; localised source; hierarchy of degrees of freedom; vessel instability; fragmentation; reorganisation |
| Buddhism | *Pali canon* (MN 38, SN 12); Nāgārjuna, *MMK* | *śūnyatā*; *pratītyasamutpāda*; *anitya*; *saṃsāra* | no independent substrate; relations as primary; entities as persistent patterns of change; cyclic formation and dissolution |
| Hebrew Bible | Gen 1:1-10; Job 38:4-11; Ps 104; Prov 8:22-31 | *tohu vavohu*; *tehom*; *raqia*; separation; ordering; Wisdom as craftsman | differentiation of an indistinguishable state; phase separation; tensioned interface; successive ordering transitions; variational principle |
| Qur'an | 21:30; 11:7; 41:11; 51:47; 36:82; 55:7 | *ratq/fatq*; throne upon the water; *dukhān*; *mūsiʿūn*; *kun*; *mīzān* | splitting of a joined state; substrate + boundary; two-phase condensation; scale factor; instantaneous quench; conservation/balance |
| Hinduism | Ṛgveda 10.129 (*Nāsadīya*), 10.90 (*Puruṣa*), 10.121 (*Hiraṇyagarbha*); Chāndogya 3.14, 6.8; Bṛhadāraṇyaka 2.3; Taittirīya 2.1; *Sāṃkhya Kārikā*; Viṣṇu Purāṇa 1.3 | *Brahman*; *ṛta*; *prakṛti*/*puruṣa*; three *guṇas*; *māyā*; *kalpa*/*yuga*; *hiraṇyagarbha*; *āpas* | undifferentiated ground; cosmic order; dual source; three modes; appearance; cyclic dissolution and return; the golden germ; primordial waters |
| Zoroastrianism | *Gāthās* (Yasna 30, 44, 45); Younger Avesta; *Bundahišn*; *Dēnkard* | *Aša*/*Druj*; the two primal spirits; the seven *Amesha Spentas*; *zurvān*; the 12 000-year scheme; *Frašōkereti* | cosmic order against disorder; a two-source competition; a company of seven; unbounded time; a phased world-age; final restoration |
| Mesopotamia | *Enūma eliš* IV-VI; *Atrahasis*; *Eridu Genesis* | Tiamat split; the firmament as her half; the Deep (*Apsû*); clay and blood | partition of a body into two halves; a boundary that holds back waters; matter from a mixture |
| Greek philosophy | Hesiod, *Theogony*; Anaximander, Empedocles, the atomists (fragments); Plato, *Timaeus*; Stoic fragments | *chaos*; *apeiron*; four roots with Love and Strife; atoms and void; *chōra*; *ekpyrosis* | undifferentiated source; separation of opposites; two competing couplings; discrete units in void; a receptacle that is nothing in itself; periodic conflagration |
| Islamic kalām | al-Bāqillānī, al-Juwaynī, al-Ghazālī (*Tahāfut*, disc. 17) | atoms and accidents; occasionalism; continuous re-creation | discrete matter with no persistent state; causation as repeated creation |

Interpretive cautions are part of the record: *śūnyatā* is not the physical
vacuum; *ein sof* is not a scalar field; the Qur'anic verses are not physical
equations; *brahman* is not a field, *ṛta* is not a conservation law, and a
*kalpa* is not a bounce solution; *aša* is not a potential, the *Amesha
Spentas* are not layers of a network, and *zurvān* is not a time coordinate;
*chōra* is not a mesh or a substrate substance, the *apeiron* is not a field,
and kalām atoms are not lattice sites (re-creation is not a time step). The
translations above are the researchers' constructions.

## 2. Specifications

### ES-01 Primordial potential
**Question:** can structure emerge without assuming a metric, a time or a
pre-existing space?
**Model:** a finite graph `G = (V, E)` with no embedding; a scalar `x_v` per
node; discrete gradient flow on `E(x) = sum_{(u,v) in E} (x_u - x_v)^2` with a
constraint `sum x = 0` and `sum x^2 = 1`. **Emergent dimension** is the spectral
dimension `d_s(s) = -2 d log P(s)/d log s` from the heat kernel
`P(s) = sum_k e^{-lambda_k s}` of the graph Laplacian.
**Controls:** Erdős–Rényi and degree-preserving rewired graphs; a 2-D torus.
**Falsifier:** no plateau in `d_s`, or the same plateau for the null graphs.

### ES-05 Dependent origination
**Question:** can persistent, identifiable entities arise from relations alone?
**Model:** a dynamic graph where a node is only a bundle of its incident edges;
rewiring follows a local rule (preferential attachment with memory). **Entity** =
a connected component that survives a threshold number of rewiring steps.
**Measures:** component lifetime distribution, survival probability, degree
distributions, edge turnover.
**Controls:** static random graphs; degree-preserving rewiring; a model with
node identities but no rewiring.
**Falsifier:** the same persistence statistics in the static null, or lifetimes
set entirely by the observation window.

### ES-06 Emptiness
**Question:** can a persistent entity exist with no independent substrate,
i.e. as a pattern rather than a thing?
**Model:** the KdV equation `u_t + u u_x + delta u_xxx = 0`, which has no
preferred rest state and no potential well; small disturbances disperse. The
one-soliton `u(x,t) = A sech^2(sqrt(A/12 delta)(x - (A/3) t))` has the exact
speed law `c = A/3` and the exact width-amplitude relation.
**Measures:** propagation speed, profile against sech^2, amplitude over time,
the two KdV invariants (mass, energy).
**Controls:** the same initial data with the nonlinear term switched off
(must disperse); two values of `delta` (the width must scale as
`delta^-1/2`).
**Falsifier:** a speed that misses `A/3`, a profile that departs from sech^2,
or a null that spreads as slowly as the soliton.

### ES-18 Re-creation each instant
**Question:** can a world be stable if nothing in it persists between moments?
**Model:** a one-dimensional Ising chain under Glauber dynamics, where every
site is offered a fresh value drawn from its neighbours and from nothing else.
Glauber's exact result for a polarised chain is `m(t) = exp(-lambda t)` with
`lambda = 1 - tanh(2J/T)`, and the equilibrium correlation length is
`-1/ln(tanh(J/T))`.
**Measures:** the relaxation rate at three couplings, the equilibrium
microstate overlap, and the overlap after a single free sweep.
**Controls:** the closed form; the exact `1/e` overlap expected after one sweep
at infinite temperature; the correlation length.
**Falsifier:** a rate far from the closed form, or equilibrium memory that
survives many sweeps.

### ES-12 Seven-level emergence
**Question:** does a *dynamics* produce a level hierarchy, rather than having
one imposed by hand?
**Model:** seven **identical** Kuramoto layers in a chain, coupled through
their mean fields (`K` within a layer, `gamma` between neighbours). No level
gets its own parameters, so any ordering comes from position alone. A single
layer with Gaussian frequencies has the exact mean-field threshold
`K_c = sqrt(8/pi) = 1.5958` and an exact self-consistent `r(K)`.
**Measures:** `r(K)` per layer against the exact mean-field curve; the
coupling `K` at which each layer first reaches `r = 0.5`; the collective order
under `gamma > 0` and `gamma < 0`.
**Controls:** the isolated layer (same `K`), a coherent start for the
equilibrium curve, and the exact mean-field solution (not the near-threshold
approximation, which is 20% low at `K = 4`).
**Falsifier:** a measured curve that departs from the exact mean-field
solution, or no edge correction at all.

### ES-07 Primordial waters
**Question:** do differentiated domains emerge and coarsen from an initially
mixed conserved state?
**Model:** `d phi/dt = lap( f'(phi) - kappa lap phi )`, `f = (phi^2-1)^2/4`, on a
periodic N×N grid, semi-implicit Fourier scheme. Known asymptotics
`L(t) ~ t^(1/3)` (Lifshitz–Slyozov).
**Measures:** domain scale from the first moment of the structure factor;
free energy; mass; growth exponent.
**Controls:** linear diffusion from the same seed; different `kappa`; different
`N`.
**Falsifier:** exponent moves with `N` or `kappa`, mass not conserved, or the
linear null forms domains.
**Status: implemented** (`src/esoteric/primordial_waters.rs`,
`examples/es07_primordial_waters.rs`).

### ES-11 Cyclic creation
**Question:** can creation and dissolution recur without a singular beginning?
**Model:** a closed FLRW toy with a scalar field in a periodic potential,
`H^2 = (8 pi G/3)(rho_phi) - k/a^2`, and a bounce term from a negative-energy
component. **Measures:** number of cycles before numerical failure, minimum
scale factor, sensitivity to initial conditions.
**Controls:** the same model without the bounce term; a harmonic oscillator as
the mathematical baseline.
**Falsifier:** the cycle requires fine-tuning of the initial phase, or the
bounce is singular at every resolution.

## 3. Literature comparison

### 3.1 Primary texts (verified quotations)

The register cites loci; these are the texts, quoted from the translations
named, retrieved through the alquran.cloud and bible-api.com services on
2026-12-09. Quotations are short and attributed; nothing here is presented as
scientific content.

| locus | quotation | translation |
|---|---|---|
| Q 21:30 | "the heavens and the earth were a joined entity, and We separated them" | Saheeh International |
| Q 55:7 | "And the heaven He raised and imposed the balance" | Saheeh International |
| Q 55:8 | "That you not transgress within the balance." | Saheeh International |
| Q 55:9 | "And establish weight in justice and do not make deficient the balance." | Saheeh International |
| Q 41:11 | "Then He directed Himself to the heaven while it was smoke" | Saheeh International |
| Q 67:3 | "who created seven heavens in layers" | Saheeh International |
| Q 71:15 | "how Allah has created seven heavens in layers" | Saheeh International |
| Q 51:47 | "the heaven We constructed with strength, and indeed, We are [its] expander" | Saheeh International |
| Gen 1:2 | "The earth was formless and empty. Darkness was on the surface of the deep" | World English Bible |
| RV 10.129.1 | "THEN was not non-existent nor existent: there was no realm of air, no sky beyond it" | Griffith (1889-97) |
| RV 10.129.2 | "That One Thing, breathless, breathed by its own nature" | Griffith |
| RV 10.129.3 | "this All was indiscriminated chaos" | Griffith |
| RV 10.129.6 | "Who verily knows and who can here declare it, whence it was born and whence comes this creation?" | Griffith |
| RV 10.129.7 | *so aṅga veda yadi vā na veda*: "he verily knows it, or perhaps he knows not" | Griffith (closing clause) |
| RV 10.90.1 | "A thousand heads hath Puruṣa, a thousand eyes, a thousand feet" | Griffith |
| Chāndogya 6.8.7 | "It is the Self, and thou, O Svetaketu, art it" (*tat tvam asi*) | Müller, SBE I (1879) |
| Bṛhadāraṇyaka 2.3.6 | "the description (of Brahman): 'Not this, not this'" (*neti neti*) | VivekaVani edition |
| Purāṇic scheme | a *kalpa* = 4.32 billion years = one day of Brahmā, 1 000 yuga cycles | standard scheme (Wikipedia, *Kalpa*) |
| Y 30.3 | "there are two fundamental spirits, twins which are renowned to be in conflict" | Insler (1975) |
| Y 30.4 | "when these two spirits first came together, they created life and death" | Insler (1975) |
| Y 44.3 | "This I ask Thee. Tell me truly, Lord" - the course of sun, stars and the waxing moon | Insler (1975) |
| Y 44.5 | "Which craftsman created the luminous bodies and the dark spaces?" | Insler (1975) |
| Pahlavi scheme | a 12 000-year world-age in four 3 000-year phases, ending in *Frašōkereti* | *Bundahišn* (Middle Persian, later than the *Gāthās*) |
| Enūma eliš IV.137-140 | "He split her up like a flat fish into two halves; One half of her he stablished as a covering for heaven... And bade them not to let her waters come forth" | King (1902) |
| Timaeus 49a | "a third kind is required, which I shall call the receptacle or nurse of generation" | Jowett |
| Timaeus 49a-50 | "a universal nature out of which all things are made, and which is like none of them" | Jowett |
| kalām atomism | "an occasionalist worldview that reserved causal agency for God alone" | SEP, *Arabic and Islamic Natural Philosophy* |

**Translation variance is part of the problem, not a detail.** Q 51:47 is
rendered "expander" by Saheeh International, while other translations give
"bountiful" or "with power"; the "expanding universe" claim rests on the chosen
rendering, which is why the traditional authority quoted in 3.2 rejects it.
Q 21:30's *ratqan* becomes "a joined entity" in this translation and
"closed/joined" in the lexical study. A programme that quarried these verses
for physics would be selecting translations to fit the model - the failure mode
this section exists to block.
### 3.2 Textual scholarship (what the sources actually say)

The register above names primary loci. This section records the scholarly
positions that constrain how they may be read, and it is the evidence behind
this track's standing rule that **no tradition contains modern physics**.
The sources were checked against the online editions and translations
listed in 3.5.

| tradition | locus | scholarship | what it establishes |
|---|---|---|---|
| Kabbalah | *Sefer Yetzirah* | Kaplan (1990) distinguishes four recensions (Short, Long, Saadia, Gra); Scholem calls it "a book, small in size but enormous in influence" | the text is a letter-and-number cosmology, not a field theory; its recensions differ |
| Kabbalah | Luria, *Etz Hayim* | Scholem, *Major Trends in Jewish Mysticism* (1946), lecture 7 | *tzimtzum*, *shevirat ha-kelim* and *tikkun* are presented as mythic-theological doctrines of exile and restoration |
| Buddhism | MN 38; SN 12 | Nāgārjuna, *MMK* (Garfield trans. 1995/2006), ch. 24 | *pratītyasamutpāda* denies independent own-being (*svabhāva*); it is a thesis about existence, not a cosmological model |
| Hebrew Bible | Gen 1:1-2 | Routledge, "Did God create chaos?", *Tyndale Bulletin* 61 (2010) | *tohu wabohu* is a formless waste; whether it is created or pre-existing is disputed |
| Hebrew Bible | Gen 1:6-8, *raqia* | standard ancient-Near-Eastern reading | the *raqia* is a **solid dome** separating waters; a physical firmament, not an interface between phases |
| Qur'an | 21:30, *ratq/fatq* | "From Ratq to Fatq" (2025), lexical study | the terms mean closure and opening "in a broad, non-technical sense"; the verse is not a statement of cosmogony in modern terms |
| Qur'an | 55:7-9, *mīzān* | al-Zajjāj, *Maʿānī al-Qurʾān*; al-Ṭabarī on 55:7 | the *mīzān* is glossed as justice and fair dealing ("so that people may be equitable"), not a variational functional |
| Qur'an | 41:11, *dukhān* | al-Jalālayn and al-Ṭabarī | the heaven is "smoke" (rising vapour) when addressed; a Qur'anic image, not a condensation model |
| Qur'an | 51:47 | Mufti Ebrahim Salejee, MuftiOnline/IslamQA | "This verse does not speak about expanding... many modernists have transformed the book of Allah into a science book" |
| Qur'an | 67:3, 71:15, *ṭibāqan* | al-Qurṭubī on 71:15; Gruenwald (1980) for the Jewish seven-heaven tradition | the heavens are "layers, one above another" - a spatial hierarchy, shared with *merkavah* literature |
| Hinduism | Ṛgveda 10.129 | Griffith (1889-97); Brereton & Jamison (2014); Doniger (1981) | the hymn is **agnostic about its own account**: its last verse says the god may not know, so it cannot be quoted as a cosmology without truncation |
| Hinduism | Ṛgveda 10.90 (*Puruṣa*) | Griffith; Doniger (1981) | creation by the sacrifice and dismemberment of a cosmic person - a social and ritual hymn, later read as emanation |
| Hinduism | Chāndogya 6.8; Bṛhadāraṇyaka 2.3 | Müller (1879); standard Advaita commentaries | *tat tvam asi* and *neti neti* are statements about the self and about what cannot be predicated, not about a substrate field |
| Hinduism | *Sāṃkhya Kārikā* | Larson, *Classical Sāṃkhya* (1969) | *prakṛti* and *puruṣa* are two irreducible principles; the three *guṇas* are modes of *prakṛti*, not a three-component field |
| Hinduism | Purāṇic cycles | Viṣṇu Purāṇa; standard chronology | *kalpa* and *yuga* cycles are a **ritual-calendrical** scheme (4.32 billion years for a day of Brahmā), not a solution of the Friedmann equations |
| Zoroastrianism | *Gāthās*, Yasna 30 | Insler (1975); Boyce, *A History of Zoroastrianism* I (1975) | the twin spirits are two **choices** in thought, word and deed, not two fields; the hymn is ethical and liturgical |
| Zoroastrianism | *Gāthās*, Yasna 44 | Insler (1975) | the cosmological hymn is a **list of questions** ("This I ask Thee"), so it asserts no cosmogony to be simulated |
| Zoroastrianism | *Bundahišn* | Boyce (1975); Iranica, *Bundahišn* | the 12 000-year scheme and the detailed cosmogony are **Pahlavi**, centuries after the *Gāthās*; the elaborate model is not Zarathushtra's |
| Zoroastrianism | *Amesha Spentas* | Boyce; Iranica, *Amesha Spentas* | counted as six with Ahura Mazdā as the seventh, or as seven - the same one-and-seven ambiguity as the sefirot, and equally not a network depth |
| Zoroastrianism | *Aša* / *Druj* | standard lexicography | *aša* is truth and right order in speech and act; *druj* is its violation, not a competing scalar |
| Mesopotamia | *Enūma eliš* IV | Lambert, *Babylonian Creation Myths* (2013); Foster | the sky is a split half of a slain body, bolted to hold back her waters: this is the **background of Gen 1's dome**, so the *raqia* is a demythologised Mesopotamian partition |
| Greek | Hesiod, *Theogony* | standard editions | cosmogony by spontaneous generation from *chaos*, then sky and earth separated by castration - a genealogy, not a mechanism |
| Greek | Anaximander; Empedocles | Kirk, Raven & Schofield; SEP *Presocratics* | the *apeiron* generates opposites by separation; Love and Strife are two competing couplings - both admit analytic controls |
| Greek | atomists (Leucippus, Democritus) | DK fragments; SEP | atoms and void: the first discrete-substrate theory; its control is a lattice dispersion |
| Greek | Plato, *Timaeus* | Jowett; Zeyl, SEP *Plato's Timaeus*; Johansen (2004) | *chōra* is "a third kind", neither being nor becoming, which receives and is "like none of them" - a receptacle that is nothing in itself |
| Greek | Stoics | Long & Sedley, *The Hellenistic Philosophers* | *ekpyrosis*: periodic conflagration and exact recurrence - a cyclic cosmos with a period to predict |
| Islamic kalām | al-Bāqillānī, al-Ghazālī | Wolfson, *The Philosophy of the Kalam*; SEP; Griffel, SEP *al-Ghazālī* | bodies are atoms plus accidents, and accidents do not persist but are re-created: no state survives between moments, so identity is continuously re-made |

**Consequence.** Every "physics" reading used in this programme is a *modern
construction imposed on the text*: phase separation for the *raqia*, a
variational principle for the *mīzān*, a hierarchy of scales for the seven
heavens, and a bounce for cyclic creation. The textual scholarship supports the
opposite of a literal reading: the *raqia* is a dome, the *mīzān* is justice,
*ratq/fatq* is a broad lexical pair, and traditional authorities themselves
reject the "science book" reading of 51:47. Genesis' dome now has its
Mesopotamian background on the record: *Enūma eliš* IV has the sky made from
half of a slain body and bolted to hold back her waters, so the *raqia* is a
demythologised partition rather than a phase boundary. The programme's rule is
therefore not modesty for its own sake; it is the position the sources support. What the
simulations test is the **mathematical mechanism** named in the translation
column, never the tradition.

The Hindu sources sharpen this furthest, because the Ṛgveda states the limit
itself: after asking what covered the world before it existed, 10.129.6 asks
"Who verily knows... ?" and 10.129.7 ends *so aṅga veda yadi vā na veda*, "he
verily knows it, or perhaps he knows not." Quoting 10.129.1-3 as a cosmology
while dropping the last two verses is the exact operation this section exists
to expose. The two experiments whose motifs are also Vedic - ES-11 cyclic
creation (*kalpa* cycles) and ES-07 primordial waters (*āpas*) - are
constructions in the same sense and carry no more authority for it.

Zoroastrianism adds a second case of the same kind, differently shaped: the
cosmological hymn (Yasna 44) is a **list of questions** - "This I ask Thee.
Tell me truly, Lord" - so it asserts no cosmogony to be simulated, and the
famous 12 000-year world-age with its four phases is not Gathic at all but
Pahlavi, compiled centuries later in the *Bundahišn*. Quoting the twin spirits
of Yasna 30.3 as two competing fields is a reading of an ethical choice in
thought, word and deed; quoting the 12 000-year scheme as a cosmological
timeline uses a different text from a different millennium.

**One motif is genuinely comparative rather than physical.** *aša*, *ṛta* and
*mīzān* are all order-versus-disorder principles, and that comparison is
textual: it concerns what the traditions say about right order, not what any
field does. ES-10 measures a conserved balance; the resemblance to *mīzān* is
a resemblance of names, and the experiment is calibration of a log-gas, no
more.

### 3.2b What the Zoroastrian material would suggest, and what is not run

Naming the mechanisms is cheap; implementing them is not, and none of the
following is implemented. They are recorded so that a future increment starts
from a specification rather than an enthusiasm:

| motif | candidate model | relation to what exists |
|---|---|---|
| twin spirits (Y 30.3) | two competing order parameters with a shared drive | new; the core has a two-field example, the ES track does not |
| four-phase 12 000-year age | a staged world-age with alternating expansion and contraction | a variant of ES-11, whose bounce count is already parameter-sensitive |
| seven *Amesha Spentas* | a seven-member company with one head | the same counting ambiguity as ES-12's seven layers; ES-12 already shows a ladder is collective, not graded |
| *Frašōkereti* | a restoration rule that returns the system to its created state | related to ES-04, whose repair is exact only because it re-adds the removed edges |
| *aša* against *Druj* | order versus disorder as competing attractors | new; would need a specification and a closed-form control like ES-09's |
| *chōra* (Timaeus 49a) | a field that carries relations only, no substance | new; ES-06 is closest, but its field carries an amplitude |
| kalām atomism | a lattice resampled from scratch each step, so nothing persists | **new and simulable**; control: the autocorrelation decay rate set by the resampling |
| *Enūma eliš* partition | one mass divided by a boundary that holds back a fluid | variant of ES-07/ES-04; control: mass conserved across the boundary |

The honest summary: the Zoroastrian corpus suggests the same five motif classes as
the others (order, duality, company-of-seven, phased cycle, restoration), which is
precisely why matching a tradition to a model is weak evidence. A new experiment
would be justified by a *closed-form control* it makes available, not by the
tradition that suggested it.

### 3.3 Physics literature

- **Phase separation:** Cahn & Hilliard (1958); Lifshitz & Slyozov (1961) for the
  `t^(1/3)` coarsening; Bray, "Theory of phase-ordering kinetics", *Adv. Phys.*
  43 (1994) 357-459 for the scaling picture; Garcke et al. (2003) on transient
  coarsening, and the large-scale 2-D simulations (*Physica A*, 1994) for the
  exponent; the 1-D literature reports that domains can **arrest** in a finite
  domain, which is why ES-07 does not switch to 1-D as a cheap repair.
- **Emergent geometry:** Causal Sets (Bombelli-Lee-Meyer-Sorkin 1987), Causal
  Dynamical Triangulations (Ambjørn-Jurkiewicz-Loll), Group Field Theory
  (Oriti), tensor networks and MERA (Swingle 2012), graph-based spacetime models
  (Konopka; Markopoulou-Smolin).
- **Relational ontology:** Rovelli's relational quantum mechanics and loop
  quantum gravity's spin networks; the philosophical literature on structural
  realism.
- **Nonlinear waves:** Zabusky & Kruskal (1965) for the KdV soliton and its
  invariants; Kuramoto (1975) and Strogatz for the mean-field threshold used in
  ES-12.
- **Clock models:** the `Z_n` clock model's universality changes near `n = 4-5`,
  which is why the vacua ladder (`n = 3, 4, 6, 7, 9`) is not numerology.
- **Novelty statement:** a model is not novel because a tradition inspired it.
  Novelty must come from mathematics, dynamics, explanatory power or a
  discriminating prediction.

### 3.4 Emanation as a shared structure, not a shared physics

Ibn Gabirol's Neoplatonic "ever-descending chain of being" (SEP, *Ibn Gabirol*),
the sefirotic chain, and the Upaniṣadic "from that, verily, this was born"
(Taittirīya 2.1) with the *Sāṃkhya* sequence of *tattvas* are all hierarchies
of derived levels, and ES-02/ES-12
show what such a hierarchy can and cannot be: a compact spectrum is easy to
impose (ES-02) and is not generated by a dynamical ladder (ES-12). That is a
statement about descriptive economy, not about either tradition's truth.

### 3.5 Sources consulted

- Kaplan, *Sefer Yetzirah: The Book of Creation in Theory and Practice* (1990).
- Scholem, *Major Trends in Jewish Mysticism* (1946), lecture 7.
- Nāgārjuna, *Mūlamadhyamakakārikā*, trans. Garfield (1995; 2006).
- Routledge, "Did God create chaos?", *Tyndale Bulletin* 61 (2010).
- "From Ratq to Fatq: Grammar, Meaning, and the Limits of Cosmological
  Interpretation in Qur'an 21:30" (2025), abstract.
- al-Zajjāj, *Maʿānī al-Qurʾān*, on 55:7; al-Ṭabarī on 55:7; al-Qurṭubī on 71:15.
- Mufti Ebrahim Salejee, "Proving scientific theories from the Qur'an",
  MuftiOnline via IslamQA (accessed 2026-12-09).
- Qur'an translations: Saheeh International, via the alquran.cloud API
  (accessed 2026-12-09); Genesis: World English Bible, via bible-api.com
  (accessed 2026-12-09). Sefer Yetzirah and Mulamadhyamakakarika were
  consulted only through the secondary works above: the online text
  editions at sacred-texts.com and Sefaria were blocked, so no quotation
  from them is given.
- Gruenwald, *Apocalyptic and Merkavah Mysticism* (Brill, 1980).
- Bray, *Theory of phase-ordering kinetics*, Adv. Phys. 43 (1994) 357-459.
- SEP, *Solomon Ibn Gabirol* (emanation entry).
- Ṛgveda 10.129 in Griffith's translation, with Aufrecht's accented Sanskrit,
  Theosis Library verified edition (accessed 2026-12-09); Ṛgveda 10.90
  likewise; `rigveda.live` for the Sanskrit of 10.90.1.
- Chāndogya Upaniṣad 6.8.7, trans. Müller, *Sacred Books of the East* I (1879).
- Bṛhadāraṇyaka Upaniṣad 2.3.6, VivekaVani edition (accessed 2026-12-09).
- Larson, *Classical Sāṃkhya: An Interpretation of Its History and Meaning*
  (1969); Brereton & Jamison, *The Rigveda* (2014); Doniger, *The Rig Veda:
  An Anthology* (1981); Dimmitt & van Buitenen, *Classical Hindu Mythology*
  (1978) for the Purāṇic cycles.
- Wikipedia, *Kalpa (time)*, for the 4.32-billion-year figure (accessed
  2026-12-09); the Purāṇic scheme is cited as a chronology, not a physics.
- *Gāthās*, trans. S. Insler, *The Gathas of Zarathushtra* (1975), verses
  Y 30.3, 30.4, 44.3, 44.5 via zoroastrian.org.uk (accessed 2026-12-09).
- Boyce, *A History of Zoroastrianism*, vol. I (Brill, 1975); Boyce.
  *Textual Sources for the Study of Zoroastrianism* (1984); Skjærvø, *The
  Spirit of Zoroastrianism* (2011).
- *Encyclopaedia Iranica*, articles *Bundahišn*, *Amesha Spentas*, *Cosmogony
  and Cosmology* (cited from the article pages and abstracts; the Iranica
  site itself returned a challenge page, so no quotation is taken from it).
- *Bundahišn* chapter 1 for the 12 000-year scheme, as summarised in Boyce
  (1975) and Iranica; no full translation was fetched.
- *Enūma eliš*, tablet IV, trans. King, *The Seven Tablets of Creation* I
  (1902), lines 137-140 via akashacodex.com (accessed 2026-12-09); Lambert,
  *Babylonian Creation Myths* (2013); Foster, *Before the Muses* (2005).
- Plato, *Timaeus* 49a-50, trans. Jowett, via fulltextarchive.com (accessed
  2026-12-09); Zeyl, SEP *Plato's Timaeus*; Johansen, *Plato's Natural
  Philosophy* (2004).
- Kirk, Raven & Schofield, *The Presocratic Philosophers* (2nd ed., 1983);
  Long & Sedley, *The Hellenistic Philosophers* (1987).
- Wolfson, *The Philosophy of the Kalam* (1976); Griffel, SEP *al-Ghazālī*;
  SEP *Arabic and Islamic Natural Philosophy and Natural Science*.
## 4. Assumptions and limitations (shared)

- The translations are researchers' constructions, not the traditions' own
  claims.
- Every experiment uses a finite grid or graph; finite-size scaling is required
  before any continuum claim.
- Numerical artefacts (discretisation, boundary conditions, solver limits) are
  falsifiers, not footnotes.
- A spectral or graph dimension is not physical spacetime.
- Results are classified; only a physical classification would need independent
  replication and, eventually, observation.

## 5. Results format

Every run prints line-oriented records so experiments are comparable:

    experiment=ES-07 version=1 N=128 L=100 dt=0.05 kappa=1.0 seed=20261209
    step=500 t=25.0 L=8.13 mass=0.0500000000 energy=0.012345
    ...
    chi2_kind=domain_growth exponent=0.32 mass_drift=1e-14 energy_drift=1e-3

The trailing `chi2_kind` line is the experiment's summary statistic, so a
tables-of-runs comparison needs no parsing of prose.

## 6. Protocol fields (per experiment)

ID and version; tradition and passage; concept and context; translation;
assumptions; state variables and equations; initial and boundary conditions;
parameter ranges; numerical method and convergence; seeds; results and
uncertainties; null comparisons; falsification criteria; classification;
limitations.

## 7. Status

| ID | Experiment | Status |
|---|---|---|
| ES-07 | Primordial waters | **implemented and run** |
| ES-05 | Dependent origination | **implemented and run** |
| ES-01 | Primordial potential | **implemented and run** |
| ES-11 | Cyclic creation | **implemented and run** |
| ES-08 | Light and darkness | **implemented and run** |
| ES-10 | Cosmic measure | **implemented and run** |
| ES-04 | Vessel fragmentation | **implemented and run** |
| ES-09 | Cosmic command | **implemented and run** |
| ES-02 | Emanation cascade | **implemented and run** |
| ES-03 | Primordial contraction | **implemented and run** |
| ES-06 | Emptiness | **implemented and run** |
| ES-12 | Seven-level emergence | **implemented and run** |
| ES-18 | Re-creation each instant | **implemented and run** |
| ES-19 | The refused cosmology | **illustrative only**: the reconstruction horizon `ln(1/eps)/lambda` holds at fixed grid (`A = 1.30-1.35`, linearity 0.13%) but `lambda ~ N^-2.76`, so the horizon diverges with resolution; the falsifier is triggered and the claim is recorded as a grid artefact (`paper/esoteric_results.md`) |
| ES-13..ES-17 | cross-tradition | **compared** in `paper/esoteric_cross_tradition.md`: ES-13 is exact (shared interface functional), the rest illustrative |