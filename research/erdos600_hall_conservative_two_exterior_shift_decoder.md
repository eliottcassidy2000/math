# Exact Hall decoding with two exterior parents and conservative shifts

The [one-exterior-parent decoder](https://github.com/eliottcassidy2000/math/blob/8805968346c0ff135c0a6e4f64ec6c7a2184ef88/research/erdos600_hall_high_valence_one_exterior_parent_decoder_erdos_20261214.md) anchors each free component directly from a terminal row. Two exterior parents in the same row need not give an anchor. The following extension instead removes their **conservative linear shifts**, and retains the original support as an extra family of linear anchors.

**Model and theorem.** There are h terminal coordinates z, and n exterior coordinates y. After an invertible signed rational diagonal gauge of the exterior, suppose each row with two exterior parents has cost
```
 c_e |y_u − y_v − D_e(z)|,       c_e>0,
```
where D_e is a rational linear form with D_(vu)=−D_(uv). The row may use arbitrarily many terminals. This includes exterior-only rows with D_e=0. All rows with at most one exterior parent may have arbitrary rational coefficients. Assume the D_e form a gradient: there exist rational linear forms P_v with D_(uv)=P_u−P_v, equivalently every exterior cycle has zero sum as a *linear form*, not merely at one trial value of z. Then the exact leakage ratio with positive weighted original source ℓ¹ mass is computable in
```
 2^h (m+n+1)^(2 max(h−1,0)) poly(input bits),
```
where m is the number of rows. This permits arbitrarily many two-exterior-parent crossing rows. If the model fails the gradient condition on k supplied rows only, moving their exterior endpoints into the terminal set gives the same bound with h replaced by at most h+2k.

## 1. Transport terminal shifts through the exterior graph

Construct the P_v by adding linear forms along each spanning forest and check its remaining edges. Substitute
```
 w_v = y_v − P_v(z).
```
Each two-exterior cost is now a pure difference c_e|w_u−w_v|. A row with just one exterior parent gives cost |a_e w_v+g_e(z)| after substitution, and its zero imposes the anchor w_v=L_e(z)=−g_e(z)/a_e. Terminal-only rows keep their own linear forms. The source mass, however, is not a weighted ℓ¹ norm of w. Its exterior contributions are μ_v|w_v+P_v(z)|. Hence **an original zero coordinate gives the additional anchor w_v=−P_v(z)**.

For instance, shifted comparisons with exterior forms u−v−z, v−w−2z, and w−u+3z have potentials (3z,2z,0). All three crossing rows with two exterior parents become ordinary differences after transport. The old zero y_u=0 becomes the nonconstant anchor w_u=−3z; using zero in shifted coordinates instead would change the allowed support information.

## 2. Recover a finite terminal list from the original active rank

Use the [active-minor certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md) on the original coordinates. An optimum has a one-dimensional nullspace of its zero row equations **together with** the equations setting its dead coordinates to zero. The shift is invertible and linear in the joint variables (w,z), so preserves that nullspace dimension.

Take a nonempty live terminal set S and contract every active difference equation on the entire exterior, including vertices with original value zero. A component with no anchor would add a free scalar direction to the nullspace independent of the given solution with a nonzero terminal; therefore every component is anchored. Substitute one anchor per component. Any other anchor on that component gives equality between two linear forms from the common family
```
 {L_e : rows with one exterior parent} ∪ {−P_v : exterior vertices}.
```
The remaining terminal equations are these pairwise differences, and active terminal-only rows. There are at most O((m+n+1)²) candidates. Their rank on S is |S|−1. Enumerate this many independent equations after choosing S, normalize a fixed live terminal in S to 1, and solve. This lists the terminal vector of some optimum. Impossible guessed equalities do no harm: every ensuing candidate is evaluated in the actual original objective.

## 3. Conditioned cuts and the all-zero terminal case

For a trial z the exterior alphabet consists of the values of all anchor forms at z, plus zero. At the captured optimum every exterior component has such a value. Each pure difference is Monge on the common ordered labels; each remaining row is unary or constant. The mass μ_v|w_v+P_v(z)| is also unary at fixed z. Therefore the original leakage-minus-trial-mass objective is exactly an ordered min-cut. Use exact rational separation as in the one-exterior result. Computing P_v and solving the small linear systems preserves polynomial coefficient bit lengths.

If z=0, every shift vanishes, and all non-difference rows are unary or zero. Taking coordinatewise absolute values and then one LP finds this branch. Thus neither search needs to assume all terminals are live.

If there are k supplied violations of the gradient condition, promote both exterior parents of each such row into the terminal set. Those rows become wholly terminal, and the remaining shifted comparisons are restrictions of a gradient on the original exterior with the violating rows removed. No row's cost is dropped. This is an extension within the finite Hall model, not a solution of the fixed-order Erdős #600 gap.


### Exact finite comparison

The following 125 one-terminal, three-exterior weighted instances compare the shifted anchor alphabet to all active minor rays. The three two-exterior comparisons have conservative shifts including nonzero shifts. All determinant and ratio comparisons remain within safe integer arithmetic for these fixtures. This tests the exact alphabet, not performance of the min-cut implementation.

```js
let seed=149;
function rnd(b){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%b}
const det=A=>!A.length?1:A[0].reduce((s,a,j)=>s+(j%2?-1:1)*a*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));
for(let c=0;c<125;c++){
 const p=Array.from({length:3},()=>rnd(9)-4), terms=[], labels=new Set([0,...p.map(q=>-q)]), M=I.map(()=>1+rnd(5));
 for(let u=0;u<3;u++)for(let v=u+1;v<3;v++){const r=[p[v]-p[u],0,0,0];r[u+1]=1;r[v+1]=-1;terms.push(r);}
 for(let i=0;i<4;i++){const u=rnd(3),g=rnd(11)-5,r=[g,0,0,0];r[u+1]=1;terms.push(r);labels.add(-g-p[u]);}
 terms.push([rnd(5),0,0,0]);
 const R=[...terms,...I];const f=x=>{const den=x.reduce((s,a,j)=>s+Math.abs(a)*M[j],0);
  return den?[terms.reduce((s,r)=>s+Math.abs(r.reduce((a,b,j)=>a+b*x[j],0)),0),den]:null;};
 let b=null,t=null;const upd=(o,v)=>v&&(!o||v[0]*o[1]<o[0]*v[1])?v:o;
 for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)for(let k=j+1;k<R.length;k++){
  const A=[R[i],R[j],R[k]];
  b=upd(b,f(I.map((_,l)=>(l%2?-1:1)*det(A.map(row=>row.filter((_,j)=>j!==l))))));}
 for(const x of labels)for(const y of labels)for(const z of labels)t=upd(t,f([1,x+p[0],y+p[1],z+p[2]]));
 for(let mask=1;mask<8;mask++)t=upd(t,f([0,mask&1,mask>>1&1,mask>>2&1]));
 if(b[0]*t[1]!==t[0]*b[1])throw Error([c,b,t]);
}
console.log("125 exact comparisons passed");
```


## Bounded shift faults need not become terminals

For the same normalized two-exterior model, suppose deleting k supplied rows makes the shift family a gradient. Keep the original h terminal coordinates. Use the gradient on the good rows to shift all exterior vertices as before. Each marked row is then a shifted difference `c|w_u−w_v−Δ_i(z)|` with a rational linear form Δ_i. It still contributes to leakage; at pinned z this table is Monge on the common ordered labels, since `|s−(t+c)|` is Monge for any fixed translation c.

Define the at-most-3^k linear forms
```
 C = {Σ_i ε_i Δ_i : ε_i∈{−1,0,1}}.
```
In the active-zero graph every simple path or fundamental cycle uses each marked row at most once. Thus every active cycle imposes a zero of one form in C, and along a spanning tree of each active component all vertex values are one anchor form plus a member of C. Each component must be anchored whenever an original terminal is live: varying an unanchored component by a common scalar would add an independent null direction. Other anchors must agree after the corresponding path transport, giving terminal equations L−L′+D=0 with original anchor forms L,L′ and D∈C. The terminal-only rows still give their own equations. Conversely these path and cycle equations are exactly the elimination of the active component equations, so their rank on the live terminal set is h_live−1.

Therefore no extra terminals are needed. Use those terminal hyperplanes in place of the old menu, and the free alphabet of evaluated forms L+D together with zero. The same exact min-cuts yield runtime
```
 2^h · 3^{k max(h−1,0)} · (m+n+1)^{2 max(h−1,0)}
      · poly(3^k,input bits).
```
In particular this is fixed-parameter in the number of shift faults for any fixed original terminal count: the polynomial exponent in m+n does not grow with k. With all terminal values zero, even the marked shifts vanish, so the old nonnegative LP still applies. Unlike a general gain-ungauged row, a marked shift does not interfere with the single ordered comparison used by the cut.
