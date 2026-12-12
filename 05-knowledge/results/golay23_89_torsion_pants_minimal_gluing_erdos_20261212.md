# Binary Golay pants: the 89-state seam and a marked 55|34 split

**PROVED finite model; explicit counts are FINITE-EXACT.** A continuation of the [23-cell binary Golay decoder](heraclitus_golay23_centroid_89_and_collatz_ghost_primes_20261212.md), the [ternary Golay–Witt chart](golden_golay_witt_paley_11_pythagorean_lift_erdos_20261212.md), and the [flat palette pants](kaczynski_palette_pants_and_fermat_multiplier_channels_20261211.md). This does not identify the Fibonacci 55|34 cut with a Golay fiber, explain the Collatz ghost at 31, or prove Erdős #592.

## The exact torsion mark for the centroid

Use F=F₂¹¹ with ζ the order-23 root of g=X¹¹+X⁹+X⁷+X⁶+X⁵+X+1. The perfect decoder attaches to every nonzero x the centroid c(x)∈F₂₃ of its unique nonempty support of size at most three. The action of `ζ·` shifts the support and adds 1 to its centroid. Consequently the centered section s(t) is well-defined by c(s(t))=0 and s(t)²³=t, for every t in the actual multiplicative torsion group μ₈₉. In fact

    x ↦ (c(x), x²³)

is a bijection onto F₂₃ × μ₈₉: each orbit of multiplication by ζ has every centroid exactly once, and x²³ is constant on precisely that orbit. This statement is about μ₂₃-cosets, not about μ₈₉-orbits being centroid fibers.

The flat multiplicative charge is n(x)=15 log_ζ(x⁸⁹) mod 23; 15 is the inverse of 89 mod 23. Put f(t)=n(s(t)), so n(x)=c(x)+f(x²³). For two incoming cuffs x,y and outgoing xy the actual marked gluing is

    (a,t) · (b,u) = (a+b+κ(t,u), tu),
    κ(t,u) = f(t)+f(u)−f(tu).

The two ways to glue a four-boundary piece agree by cancellation of the intermediate f-term. In unmarked coordinates the defect is a coboundary, so there is no nonzero cohomology class here. The defect is nevertheless measurable with the centroid marks fixed. For example the centered leader {1,22} has f=10, whereas the singleton {0} has f=0.

**Sharp state bound.** Suppose a summary of the first factor must enable every product centroid, with the second factor known. Two different first factors at the same centroid cannot share its summary. If t≠t′ and their outputs agreed for all centered partners u, the formula would force f(tv)−f(t′v) to be constant in v. Iterating translation by t′/t (which has order 89) makes 89 times the constant zero modulo 23, so the constant is zero. The translation is one full 89-cycle; hence f would be constant, contradiction. Thus even within a single centroid exactly **89** residual states are necessary and sufficient, without assuming linearity of the summary. This is one concrete obstruction to transferring a centroid-only proof through repeated gluing.

## A charge split of 55 and 34, with an explicit hostile control

Frobenius gives f(t²)=2f(t), and 2 generates QR₂₃ of order 11. The nonidentity elements of μ₈₉ form eight Frobenius orbits. In the displayed encoding choose y=34=X⁵+X as generator of μ₈₉. Representatives t=y^i and their f are

    i     0  1  3  5  9 11 13 19 33
    f     0  6 11 14 17  3 19  1 22 .

The eight nontrivial orbits separate into five with nonsquare nonzero charge, and three with square charge. Thus **55** states point toward zero in the Paley(23) orientation convention v→w iff w−v is a square, and **34** do not (33 square charges and one zero). The binary split is intrinsic to the chosen marked cyclic chart, not to the raw size 89 alone. It does not identify these subsets with particular Fibonacci intervals. In fact it is **different even from the other Golay 55|34** found by counting transitive triples: the two 55 sides overlap in **33** states. The charge side also contains 11 cyclic triples and 11 pairs, while the transitive side includes 22 square-charge states. Thus no incidence-preserving permutation that preserves leader size can simply identify these two 55 sides.

One hostile test comes from the [Gaussian direction and Petersen relay](fermat_orientation_cubic_moore_transition_20261209.md). Since 89=5²+8², r=5/8 mod 89=34=−55 with r²=−1. On the torsion clock, t↦t^34 sends all 33 square-charge states to the nonsquare side, but only 33 of the 55 go back to square charge, and 22 stay nonsquare; zero is fixed. So the Gaussian quarter turn does **not** simply swap the wings. The two rails with steps 1 and r, joined by a matching, give G(89,34) of diameter 9 (exact replay), not a cubic Moore completion. At 5 the parallel construction G(5,2) is Petersen of diameter two, attaining the cubic Moore count. Meanwhile each odd cycle C_(2d+1) attains the degree-two Moore bound at diameter d. Three Berggren children and the back edge are four incident tree edges, not a claim that this tree has graph degree two. The [rooted tetrahedral archive](moore_3_5_15_interpolation_hinge_spc_20261208.md) similarly keeps the forward choices, graph valency, and global colors distinct.

## The prime quartet, once as a gluing and once as a puncture test

The [decimal prime quartet](decimal_prime_quartet_aliquot_circuit_20261209/README.md) uses 101,103,107,109, so 101+109=103+107. On the marked y-clock their exponents are 12,14,18,20 mod 89. The two balanced products of centered states have the same outgoing torsion y³², but the centroids differ: 0 for (12,20), and 17 for (14,18). Their defect difference is 6 mod 23. Also 14/12=16 mod 89 makes the 101 and 103 marks share a Frobenius charge side in every generator gauge. In the fixed y gauge all four are in the 55 side; across the 88 possible generators this happens in 22 gauges, so the four-way agreement is not intrinsic. The older [signed 89/11 transfer](signed_89_11_curvature_moore_layers_20261208.md) concerns a marked matrix congruence, beyond the shared decimal residue 89≡−11 (mod 100). Here those exponents act differently: 89 erases μ₈₉ under powering and −11 permutes it. Thus the decimal equality does not preserve the seam.

On the *coordinate* chart instead, normalize the same quartet by x↦(x−105)/2, giving Q={1,2,21,22} mod 23. Every four marked coordinates have a unique disjoint three-error completion: decode their syndrome with a leader of size ≤3, and minimum distance seven forces it to be disjoint and have size exactly three. For Q the syndrome is 702 in the displayed binary polynomial encoding and the completion is {5,6,14}. The three added marks form a transitive Paley triangle and have centroid 16, while Q has centroid zero. Reflection x↦−x fixes Q but sends its completed seven-set to syndrome 1508, not zero in this punctured code. So the literal four-to-three gluing exists and loses a mark if one forgets which code/puncture is used; it is not a recursive Berggren map. For an exact symmetry check, every symmetric quartet is a translate and square dilation of one of the five representatives ±{1,b}, b=2,3,4,5,7 (ratios taken up to sign and inverse). Their companion triples are all transitive, with centroid displacements 16,2,3,22,2. They occupy four affine triple orbits; the orbit that occurs twice has opposite quadratic displacement signs on its two preimages. Thus the companion triple plus this one sign recovers the symmetric quartet.

## Simple group versus tournament, with three different symmetry requests

- On the **additive** pants x+y+z=0, a symmetry on points preserving the relation is F₂-linear (zero is fixed from the relation with x repeated). With the 23 singleton states marked, this is the automorphism group of the perfect code, [the simple Mathieu group M₂₃](https://doi.org/10.1017/CBO9780511525933.003).
- Requiring also that the centroid fibers be permuted leaves exactly F₂₃⋊QR₂₃, the square-affine Paley action. Singleton marks identify the cell permutation π. The midpoint of a two-error support forces π((i+j)/2)=(π(i)+π(j))/2. Already the 23 pairs {x−1,x+1} force constant successive differences, hence π(x)=a x+b. Remove the translation. The linear map must take each ζ^i to ζ^(ai), so g(ζ^a)=0. Its roots are the Frobenius orbit ζ^(2^j), exactly the square multipliers. Conversely those maps are translations and Frobenius and preserve the partition. This argument marks the singleton set from the outset; it does not assume that the naked partition identifies those marks.
- Requiring preservation of **both actual group laws** (additive and multiplicative) leaves field automorphisms, just the cyclic group of order 11 generated by Frobenius. For example multiplication by ζ is an additive linear map and a centroid translation, but not a multiplicative automorphism.

For [the #592 fusion problem](erdos592_ranked_biclique_owners_and_tensor_slots_erdos_20261212.md), the useful lesson is the difference between retaining a local symmetry or count and retaining compatibility with *all* later partners. The 89-state lower bound provides a finite hostile test for a proposed quotient; it does not transfer the Golay multiplication law to Darby's ordinal witness or certify an infinite independent set.

## Exact replay

JavaScript checks all nonzero syndromes, all 89² pairs of centered states, discrimination of the 89 residual states, the multiplier restriction, the Gaussian direction and two rail diameters, the quartet gauge census, and the punctured seven-block.

```js
const p=23,mask=2047,g=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const R=n=>Array.from({length:n},(_,i)=>i),c=(q,x)=>((x%q)+q)%q,ck=(x,m)=>{if(!x)throw Error(m);};
function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a>>11)a^=g;}return r;}
function pow(a,n){let r=1;while(n){if(n&1)r=mul(r,a);a=mul(a,a);n>>=1;}return r;}
const z=2,Z=R(23).map(i=>pow(z,i)),log=new Map(Z.map((x,i)=>[x,i]));
const ctr=new Map(),wt=new Map();function put(x,a,w){ck(!ctr.has(x),"leader uniqueness");ctr.set(x,c(23,a));wt.set(x,w);}
for(let i=0;i<p;i++){put(Z[i],i,1);for(let j=i+1;j<p;j++){put(Z[i]^Z[j],12*(i+j),2);for(let k=j+1;k<p;k++)put(Z[i]^Z[j]^Z[k],8*(i+j+k),3);}}
const y=R(2047).map(x=>x+1).find(x=>x!==1&&pow(x,89)===1),Y=R(89).map(i=>pow(y,i)),logY=new Map(Y.map((x,i)=>[x,i])),t=new Map();
for(const x of ctr.keys())if(ctr.get(x)===0)t.set(pow(x,23),x);
const f=Y.map(v=>c(23,15*log.get(pow(t.get(v),89)))); // 89=20 mod23, inverse 15
errCheck();
function errCheck(){
 ck(t.size===89&&Y.every(v=>t.has(v)),"torsion chart");
 for(const x of ctr.keys()){
  const u=logY.get(pow(x,23));
  ck(c(23,ctr.get(x)+f[u])===c(23,15*log.get(pow(x,89))),"split");
  ck(f[c(89,2*u)]===c(23,2*f[u]),"Frobenius");
 }
 for(let i=0;i<89;i++)for(let j=0;j<89;j++)ck(ctr.get(mul(t.get(Y[i]),t.get(Y[j])))===c(23,f[i]+f[j]-f[c(89,i+j)]),"pants");
 for(let i=1;i<89;i++)ck(R(89).some(j=>c(23,f[j]-f[i+j<89?i+j:i+j-89]+f[i])!==0),"state distinguish");
}
const H=new Set(R(11).map(i=>c(23,(i+1)**2))),cl=x=>!x?"zero":H.has(x)?"QR":"NQR";
const count={},orbits=[],seen=new Set();for(let i=0;i<89;i++){const k=cl(f[i]);count[k]=(count[k]??0)+1;if(seen.has(i))continue;let j=i;do{seen.add(j);j=c(89,2*j);}while(j!==i);orbits.push([i,f[i],wt.get(t.get(Y[i]))]);}
const quartet=[101,103,107,109].map(n=>[n,c(23,n),c(89,n),f[c(89,n)],cl(f[c(89,n)])]);
console.log({y,count,orbits,quartet,centerPair:ctr.get(Z[1]^Z[22]),centerPairT:logY.get(pow(Z[1]^Z[22],23)),centerPairF:c(23,15*log.get(pow(Z[1]^Z[22],89))) });

const shift=Array.from({length:89},(_,i)=>[cl(f[i]),cl(f[c(89,34*i)])]).reduce((h,x)=>(h[x]=(h[x]??0)+1,h),{});
const qg={};for(let m=1;m<89;m++){const a=[12,14,18,20].map(i=>cl(f[c(89,m*i)])).join(',');qg[a]=(qg[a]??0)+1;}
const L=ctr.get(mul(t.get(Y[12]),t.get(Y[20]))), RR=ctr.get(mul(t.get(Y[14]),t.get(Y[18])));
ck(c(23,L-RR)===6,"quartet defect");
function diameter(n,r){let diam=0;for(let a of [0,n]){
 const q=[a],d=R(2*n).map(()=>-1);d[a]=0;for(let k=0;k<q.length;k++){
 const j=q[k],b=j>=n, x=j%n,s=b?r:1;
 for(const y of [c(n,x+s)+(b?n:0),c(n,x-s)+(b?n:0),x+(b?0:n)])if(d[y]<0){d[y]=d[j]+1;q.push(y);}
 }diam=Math.max(diam,...d);
 }return diam;}
console.log({shift,L,RR,f32:f[32],qg,G5:diameter(5,2),G89:diameter(89,34)});

const gx=x=>[0,1,5,6,7,9,11].reduce((s,k)=>s^pow(x,k),0);
for(let a=1;a<23;a++)ck((gx(Z[a])===0)===H.has(a),"affine multiplier");
const decode=new Map([[0,[]]]);
for(let i=0;i<23;i++){decode.set(Z[i],[i]);for(let j=i+1;j<23;j++){
 decode.set(Z[i]^Z[j],[i,j]);for(let k=j+1;k<23;k++)decode.set(Z[i]^Z[j]^Z[k],[i,j,k]);
}}
const syn=S=>S.reduce((x,i)=>x^Z[i],0),Q=[1,2,21,22],three=decode.get(syn(Q)),B=[...Q,...three];
ck(syn(Q)===702&&String(three)==="5,6,14"&&syn(B)===0&&syn(B.map(i=>c(23,-i)))===1508,"marked puncture");
ck(syn([0,1,2,13,15,18,21,22])===0,"moved puncture");
ck(c(89,34**2)===88&&c(89,5*78)===34,"Gaussian direction");
console.log({Q,three});

const cyc=S=>{const [i,j,k]=S,D=[j-i,k-j,i-k].map(d=>H.has(c(23,d)));return D[0]===D[1]&&D[1]===D[2];};
const cross={};for(let i=0;i<89;i++){const v=t.get(Y[i]),S=decode.get(v),k=cl(f[i])+','+(S.length===1?'singleton':S.length===2?'pair':cyc(S)?'cyclic':'transitive');cross[k]=(cross[k]??0)+1;}
console.log({cross});
const representatives=[2,3,4,5,7].map(b=>{
 const Q=[1,b,23-b,22],T=decode.get(syn(Q)), cc=c(23,8*T.reduce((x,y)=>x+y,0));
 ck(T.length===3&&!cyc(T)&&cc!==0,"symmetric quartet companion");
 const normalized=[...H].map(a=>T.map(t=>c(23,a*(t-cc))).sort((x,y)=>x-y).map(x=>String(x).padStart(2,"0")).join(",")).sort()[0];
 return [b,T,cc,normalized];
});
ck(new Set(representatives.map(x=>x[3])).size===4,"companion orbit collision");
const repeated=representatives.filter(x=>representatives.some(y=>y!==x&&x[3]===y[3]));
ck(repeated.length===2&&new Set(repeated.map(x=>cl(x[2]))).size===2,"one-bit companion inverse");
console.log({representatives});
```
