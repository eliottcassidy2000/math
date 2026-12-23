# Fault-tolerant target-only span tariff on the hybrid Gilbreath erasure/readiness tree

2026-12-23. Generalize the all-exact quotient 86fbb0f6 and physical metric 12fd80a0 to Gauss's mixed optimum c4de3402. The E blocks require parity recovery for their exact-state certificate; the B blocks only require binary readiness, so their parities must be treated as unknown nuisance variables, not assumed known.

## Target-forest theorem

All block gauge bits are independent under the given coarse integer sums, and each prefix coefficient state is a vertex of the spine-and-leaf tree. Color a tree edge E if its block parity must be recovered, B otherwise. Let e=#E edges. Remove the B edges and discard isolated vertices. The remaining E forest has c nontrivial components and t=e+c vertices. Here the tree is abstract; physical spans can join any two prefix states via chosen representatives. Both the actual tape and all positive coarse-compatible alternative parity patterns are modeled.

For any bank of span-parity reports, let G be its graph of queried prefix pairs, allowing parallel edges when the physical intervals differ. The exact minimum distance BETWEEN assignments differing on at least one target bit is the smallest G-cut splitting endpoints of at least one E-tree edge. Every such cut is realizable: assign vertex values independently, modulo a common global shift. This is valid because all the tree-edge differences are independent gauge bits. In particular singleton cuts at all t vertices incident to E are target-relevant, and splits of only nuisance bits need not be protected.

Set m=2r+s+1 for r errors and s announced erasures. For m=1 the exact optimum is e queries: independent e target bits require e binary reports, and one raw parity per E edge attains it.

For m>=2 every target vertex has degree >=m, hence at least ceil(tm/2) reports are necessary, even allowing physically distinct parallel reports. This is attainable whenever t is even and 2<=m<=t-1, or t is odd and m is even with 2<=m<=t-1, or t>=5 is odd and m=3: choose the m-edge-connected circulant/odd-cycle-plus-chord banks of 86fbb0f6 on the t target vertices. No nuisance vertex is queried as an endpoint. An interval can cross nuisance blocks, but those unknowns disappear in any root-to-state path XOR within the measurement graph. Pairwise path XOR followed by majority (f9028171) decodes targeted edges without requiring the actual nuisance bits or a known root state. These constructions may reveal extra relative target-vertex readings, which is allowed. This is a fixed measurement bank on known block metadata, not an adaptive lower bound.

The number c is easy to compute without building the tree: scan blocks from left to right; each odd-length B block starts a fresh spine section, each even-length B block is a discarded leaf. Count the nonempty sections containing at least one E edge. Thus simply charging e+1 vertices, as if all exact blocks were adjacent, can undercount the protection cost.

## Actual mixed optimum replay

Replay the generators of 51ab1d42 and 90277735 plus the weighted frontier in c4de3402 at E weight 1, B weight 2. Our tie-selected optimum repeats its value 1915, e=817, B=549, total 4298 raw heights ambiguous. The frontier visited 17,843,665 states (peak 8388; implementation/tie-order variations are immaterial to optimum). Independent reconstructed tape had first selected start 18, last endpoint 16368; all pairwise spacing inequalities held, 2356 E alternatives exactly erased and 4106 B alternatives were binary-ready, all checked relative to that reconstructed coarse reference. Leading entries through64 and whole row64 binary. As in the source, early E blocks erase before they reach the leading boundary, while B blocks start at or beyond64.

In this optimum the E-forest has c=145 nontrivial components, t=962 target vertices. Exact robust fixed parity-span budgets:
* no error: 817;
* one erasure: 962;
* one error: 1443;
* one error plus one erasure: 1924.

This preserves the mixed optimum's 15018 exact integer reads. In particular one-error parity protection costs fewer than the 1871 needed by the all-exact count-optimum bank; neither count treats magnitude readings as unreliable.

## Physical metric, one-error case

The corresponding exact minimum *summed physical interval length* is 3e+S_E-nu_E, where S_E counts length-two E blocks, and nu_E is a maximum matching of such E blocks that are consecutive in the ENTIRE mixed selection and separated by exactly one fixed raw position.

Proof: sum the number of crossings of the e E-tree-edge cuts, which must be at least 3e. Define waste for an interval as physical length minus this count for that interval. Compared with the all-exact proof, traversing a B-tree edge also contributes waste. For every length-two E leaf, at least one of its degree-three incident reads is nonunit, and it passes a stationary fixed raw position. Mark one such read per short E leaf. Shared charge can save one unit only if two marked leaves are consecutive length-two E blocks with exactly one intervening fixed raw position; if a B block intervenes there are at least two fixed separators, so no additional sharing is possible. The exceptional paired charges form a matching. This proves total waste >=S_E-nu_E.

Attainment: choose two unit reads for every E-tree edge, then third unit for length>=3, length-two through a fixed neighbor for unmatched E leaf, or length-three jointly between adjacent matched E leaves. No B edge is read. Any target-relevant cut crosses an E-tree edge; if it crosses two or more the doubled forest gives >=4 reports; if only one the added report covers it. Thus every target-relevant cut has distance three, even when the graph is disconnected by nuisance components. The count of reports in this construction is 3e-nu_E.

The replay has S_E=406, nu_E=2. Exact minimum span length **2855**, attained with 2449 parity probes. In contrast the count-optimal one-error bank uses 1443 probes and can have longer spans. This is a different objective from parity-assisted magnitude compression.

## Reproduce target counts

Given the selected blocks in c4de3402's order, with the same E flag and zero-based positions:

~~~js
let e=0,c=0,S=0,nu=0,inSection=false;
for(let x of sel){
  if(x.E){e++;if(!inSection){c++;inSection=true}if(x.len===2)S++}
  else if(x.len%2)inSection=false;
}
for(let i=0;i+1<sel.length;i++){
 let a=sel[i],b=sel[i+1];
 if(a.E&&b.E&&a.len===2&&b.len===2&&b.a-a.a-a.len===1){nu++;i++}
}
console.log({e,c,T:e+c,S,nu,read3:Math.ceil(3*(e+c)/2),length3:3*e+S-nu});
~~~

The 215 electrical-network note and the 218 essential cover note in the new crypto-notes reading corpus offer a useful structural contrast: protecting every possible vertex cut is sufficient but unnecessarily strong when some physical internal registers only need to stay inside a closed invariant set. The mathematical scope here is the explicitly marked target forest; no security or infinite-prime conclusion is claimed.
