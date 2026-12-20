# Errata for the enumeration papers

Anyone who codes from the published enumeration papers can be tripped up by a handful of mistakes in
them. This page collects the ones we know about, so that a reader of the papers and a user of this
package see the same thing. Most are typographical. Three would give a wrong answer to someone who
copied a figure or an equation straight into code, and those are marked.

The list comes from a line-by-line audit of the papers carried out in November and December 2026.
Items are listed by paper, newest last. Where an item was checked by calculation, the check was run
against `Enumlib.jl` or against a brute-force count written for the purpose.

## Hart and Zunger, direct enumeration of alloy configurations, APL 87, 143109 (2005)

- **The 8×8×8 cell does not hold every enumerated structure.** The text says the 4096-atom 8×8×8 fcc
  cell is "the smallest fcc supercell containing all these structures commensurately". That cell's
  translation group has index 2048 = 2¹¹, so a structure fits only if its own index divides a power of
  two, and every structure with 3, 5, 6 or 7 cations fails. The intended meaning is that the cell
  encloses one unit cell of each structure, so the slip is in the word, not in the argument.
- **The N = 16 count in the Fig. 5 caption is 24 short.** The caption gives 7, 42, 391 and 2986
  configurations at x = 1/4 for cells of 4, 8, 12 and 16 cations. The correct counts are 7, 42, 391 and
  3010, by both Pólya counting and explicit enumeration. The cause is known: the Ferreira, Wei and
  Zunger algorithm used for that figure begins to undercount at n = 15.
- The x = 0.75 minimum-gap AlGaAs structure is called luzonite and described as strongly [111] ordered.
  That arrangement folds X onto Γ, not L, so the description is the opposite of what the structure does.
- Fig. 2's caption names the alloy InₓGa₁₋ₓP while the axis, the text and Fig. 5 use GaₓIn₁₋ₓP.
- The end-point effective masses attributed to the cited pseudopotential paper, 0.16 for AlAs and 0.082
  for GaAs, do not appear there as electron masses. That paper gives 0.179 and 0.099 for the
  nonrelativistic potential, which the other end-point numbers match. The 0.082 is its experimental GaAs
  light-hole mass.
- The direct-to-indirect crossover in AlGaAs is called well known at x ≈ 0.5. Experiment puts it near
  x = 0.39 to 0.40, so x ≈ 0.5 is the crossover of this pseudopotential rather than of the real alloy.
- Small things: "faced centered cubic"; "All the minimum band gap configurations except one is";
  "Ref.s. 5–15"; "AlGas"; "acknowleges"; Ref. 11 "L. Wang" should be L.-W. Wang; Ref. 20 "Shokolnikov"
  should be Shkolnikov; Ref. 22 "Nørkskov" should be Nørskov.

## Hart and Forcade, algorithm for generating derivative structures, PRB 77, 224115 (2008)

- **Eq. (3) omits the modulo step.** As printed, G′ = (L A⁻¹) R (L A⁻¹)⁻¹ G. The columns of G′ belong to
  the quotient group only after each row is reduced modulo the matching Smith normal form diagonal
  entry, as the Appendix map x ↦ P A⁻¹ x (mod D) does it. Tested on every fcc superlattice with n = 2 to
  8 and every rotation that fixes it, about 190,000 lattice points: with the modulo step the equation
  agrees with the permutation computed directly on coset representatives every time, and without it
  M·g falls outside the group in 45 to 75 percent of cases. **Code written from Eq. (3) as printed will
  be wrong.**
- **Table V, the n = 15 cumulative total is misprinted** as 3469. The running sum is 18108 + 16584 =
  34692, and the next row confirms it. A digit was lost. The thin-space digit grouping in that column
  is also misplaced throughout.
- **The Table V caption does not match the table.** The caption describes six columns, including
  Ferreira, Wei and Zunger counts, and the printed table has three. The text's statement that those
  counts begin to undercount at n = 15 has no data behind it in the paper.
- **The abstract overclaims the scope.** It says "for arbitrary parent structures". The method as given
  covers Bravais parent lattices only, which is what the body says and what the 2009 follow-up states.
  Multilattices such as hcp, diamond and perovskite need the 2009 paper.
- The Fig. 9 caption says the fraction approaches 2/N = 1/24 ≈ 5%, which is 4.2%, and the y axis is
  labeled "% unique" while plotting fractions from 0 to 0.35.
- The permutation convention slips once on p. 6. Under the convention used there, exchanging a with b
  in aaab and applying (1,2,3,0) gives bbab rather than abbb; (3,0,1,2) gives abbb. The conclusion that
  aaab and abbb are equivalent still holds.
- The Table II counts merge each structure with its a⇌b partner, which the paper does not say. For an
  alloy of two different elements the partners are different materials.
- Statements that are not quite right. "Reduces the list of labelings by a factor of n" (step 3c) holds
  only approximately, since superperiodic labelings have shorter orbits; the paper's own example reduces
  14 labelings to 4. "Superlattices which are not fixed by rotations of the parent lattice were already
  eliminated" (p. 7) describes something step 2 does not do, which is keep one superlattice per rotation
  orbit. "The seven superlattices for the H = 2 case reduce to only two" is true for fcc and bcc but not
  for simple cubic, which is also cubic and gives three. The text's timings and Fig. 3 differ by about a
  factor of two.
- Notation clashes: L is both the parent lattice and the left Smith normal form transform, and R is both
  a rotation and the right transform, two lines apart. The Appendix uses P and Q instead.

## Hart and Forcade, generating derivative structures from multilattices, PRB 80, 014120 (2009)

- **The second hcp site in the Step 1(a) example on p. 3 is wrong.** The D set is printed as
  {(0,0,0), (1/2, √3/2, c/2)}. With the printed basis the second point sits directly above a lattice
  point, which describes a simple hexagonal lattice with c halved, not hcp. On p. 4 the same set is
  printed correctly as (1/2, √3/6, c/2). **Anyone copying the p. 3 example into a code gets the wrong
  parent.**
- The opening section calls Cu₃Au "Strukturbericht L1₀". Cu₃Au is the prototype of L1₂, and the figure
  the sentence describes shows L1₀, which is CuAu.
- The Fig. 6 caption names LiI₃ and Au₅Sb while the figure labels read LiIr₃ and Au₅Sn. Au₅Sn is a known
  hcp-based phase and we found no Au₅Sb, so the figure labels look like the intended ones.
- Fig. 7 does not mark B19 as observed, though it is one of the seven observed structures of Fig. 6.
- Smaller slips: the Fig. 5 caption calls two superlattices "two equivalent multilattices"; the Table II
  caption refers to the right-hand side of the figure; the text writes T = (−1 2; 1 2) for Fig. 2(b)
  while the figure prints T = (1 2; −1 2), both giving the same superlattice; "labeling these four pairs
  with four labels" on p. 4 means with k labels; in the Appendix D = {d₀, ..., d_j} reuses j, which is
  also the index of g_j; and the Appendix does not repeat the main text's condition that π_N exists only
  when N maps the superlattice to itself.
- **Step 1(b) names the wrong symmetry group.** It says superlattices are equivalent under rotations or
  reflections in the symmetry group of the parent lattice. For a multilattice the operations must be
  those of the multilattice's space group, which can be a proper subgroup of the lattice point group.
  The paper's own examples use the right group and hcp is a case where the two coincide, so no number in
  the paper is affected, but a reader who follows the step as written undercounts. On a test two-lattice
  whose lattice has 16 point operations and whose multilattice has 8, reducing with the lattice group
  gives 5, 17, 9 and 29 superlattices for n = 3 to 6 instead of 7, 20, 13 and 39. Both `enumlib` and
  `Enumlib.jl` do it correctly. **This is the one step where the wording would give wrong numbers.**
- "The run time scales linearly with the number of unique structures found" holds only up to a factor
  that grows with n. For a multilattice the algorithm steps through all k^m labelings of each
  inequivalent superlattice, and the labelings examined per unique structure run 6.9, 17, 30, 52, 52 and
  76 at n = 2, 4, 6, 8, 10 and 12 for binary hcp, roughly 5n.
- Fig. 7 cannot be redrawn from the paper. Footnote 9 defines the measure but gives neither the number
  of shells nor the normalization.
- "Lattice Monte Carlo simulations with a billion atoms are now possible" rests on a memory statement in
  the UNCLE paper, not on a demonstration.
- The abstract says the paper predicts several as-yet-unobserved structures and never says which.

## Hart, Nelson and Forcade, generating derivative structures at a fixed concentration, Comput. Mater. Sci. 59, 101 (2012)

- **The Fig. 5 flow diagram changes t the wrong way.** On the "digit = 1" branch the box reads t = t + 1.
  The text has t = t − 1, and t must fall by one each time a 1 is placed. Run as drawn on the paper's own
  example the procedure returns 0100, which has one red atom, instead of 0110. **Anyone coding from the
  figure gets wrong configurations.**
- **The counting formula in Appendix A.2 has the wrong top entry in the multinomial.** It is printed with
  the cycle length c_i on top. The entries count how many of the m_i cycles of length c_i take each
  color and sum to m_i, so the top entry must be m_i. As printed the multinomial is undefined or zero
  whenever m_i ≠ c_i. With m_i on top the formula matches a brute-force orbit count in every small case
  we tried and gives the Ag–Pt count 379,926.
- The Fig. 7 caption says 9 of 3⁴ = 81 colorings are legal. The figure circles 10, and a direct count of
  the stated restrictions gives 10.
- The Sec. 3.2 worked example and Fig. 5 compare against "I = 1" where I is 0. The decision is the same
  either way.
- Smaller slips: "n^k = 2⁴ = 16 possible configurations" on p. 2 should be kⁿ; "a3 = 1 and c2 = green" on
  p. 3 should be c3; Fig. 3's text reads 10100 as grgrr while Fig. 2 uses the opposite color code;
  Appendix A.1 refers to site restrictions as mentioned in the introduction, which does not mention them;
  Appendix A.1 iterates from 1 to C while Sec. 3.1 indexes from 0 to C − 1; and refs. 20 and 21 point at
  SourceForge, while the Fortran code now lives at github.com/msg-byu/enumlib.
- The abstract's "run time scales linearly with the number of symmetrically distinct configurations" is
  linear in the length of the list, not in the number of distinct configurations. The crossing-out loop
  visits every one of the C slots, so the work is about C + N·|G|, and the two differ by |G|, which is
  1536 for the Ag–Pt cell of Sec. 4.
- Appendix A.1 says site restrictions were mentioned in the introduction. They were not. The hash of
  Sec. 3 is also defined for one fixed set of multiplicities, while the Fig. 7 example spans three
  compositions, so it needs one hash table per composition and the appendix does not say so.

## Morgan, Hart and Forcade, efficiency of generating derivative structures, Comput. Mater. Sci. 136, 144 (2017)

- **The one-to-one mapping claimed in Sec. 2 is not one to one.** The map from symmetry operations to
  site permutations is a homomorphism, not an isomorphism. Different operations can give the same
  permutation, as the mirror in the plane of the layer does in the paper's own example, where 144
  operations give 72 distinct permutations. The permutation group also contains the translations of
  L/L′, which are not point operations. This matters for exactly the extension the paper introduces,
  since with displacement directions the operations that act trivially on sites must be kept.
- **The 663 unique arrangements in Sec. 3.3 should be 494.** For the Fig. 4 example with two displaced
  atoms, Burnside's lemma with the layer's full symmetry gives 494, and both `enumlib` and `Enumlib.jl`
  return 494. The printed 663 is the count for the 72 operations made of translations and proper
  rotations alone, which is the group the figures name but not the symmetry of the system as drawn.
  It follows from the previous item.
- **The code released with the paper listed superperiodic structures as new ones in fixed-concentration
  runs.** Built as of July 2017 it returns 110, 1079, 47687, 675811 and 25908811 for fcc ternary at 6, 9,
  12, 15 and 18 sites, where the correct counts are 100, 1061, 47126, 675780 and 25902856. The excess is
  exactly the superperiodic structures. When no `arrows.in` file was present the arrow counters were
  never initialized, and the test for superperiodic colorings runs only when `nArrows` is zero. Fixed in
  revision 1.1.4 (September 2018), answering issue #73. Users between November 2016 and September 2018
  got duplicate structures in fixed-concentration enumerations. `Enumlib.jl` removes superperiodic
  structures with the Möbius step and is checked against Pólya counts that exclude them; see
  [Super-periodicity](super-periodicity.md).
- Eq. (1) omits the Hermite normal form condition 0 ≤ e, printing only e < f.
- "Z_si represents the cyclic group of order n" should be order s_i.
- Smaller slips: the coloring labeled (24,•,•) in Fig. 1 is drawn as the arrangement labeled 29, though
  both are diagonal pairs and the figure's point stands; "all 34 partial colorings ... (0 ≤ x_y ≤ 34)" on
  p. 147 should be 35 partial colorings with 0 ≤ x_y ≤ 34; Eq. (3) is called a mixed radix number though
  every digit has the same base; and ref. 15 prints Edward G. Effros as "G.E. Edward".
