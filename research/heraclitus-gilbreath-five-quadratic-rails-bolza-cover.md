# The Bolza octahedron covers the 953-wheel with five quadratic rails

Extending [the three- and four-rail thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/90ab22a3963bf7f812a2fa231d95f9956f5534fb/abstract-concepts/gilbreath-quadratic-three-four-rail-wheel-elliptic-thresholds.md), five translates of the quadratic residues, including zero, cover every residue at **p=953**. An attaining set is {0,3,373,580,950}. It is the only orbit at that prime under translations and nonzero **square** scalings. The corresponding Bolza family has no cover at any larger prime. For unrestricted centers the Hasse–Weil reduction gives the finite upper limit 1339; this document makes no claim of exact unrestricted optimality unless the separate all-center scan has completed.

This is an obstruction to an admissible five-rail quadratic *wheel*. It says nothing about actual consecutive primes or an unrestricted Gilbreath plateau.

## Octahedron and exact arithmetic

The five finite marks at 953 are 3 times {0,±1,±i}, with i=442 and i²=−1. Adding infinity gives the branch set of [the Bolza curve](https://arxiv.org/pdf/1904.00793#page=7), y²=z⁵−z; the original quintic differs after substitution by a nonsquare multiplier 3⁵. The octahedral projective symmetries appear over this finite field: z↦iz and z↦(z+1)/(z−1) generate the same permutations of the six vertices as over the complex numbers. Fixing infinity leaves the four square affine scalings by ±1,±i. The same geometry covers at p=569, where i=86, with the witness {0,3,258,311,566}.

The direct histograms of the number of translates covering a site, indexed from zero through five, are

    569: [0,125,160,180,80,24]
    953: [0,205,288,276,144,40].

At 953, fixing the normalized pair (0,1) gave no cover. Fixing (0,3) gave five exactly:
    
    {0,3,6,376,583}, {0,3,188,373,376}, {0,3,188,478,768},
    {0,3,373,580,950}, {0,3,580,583,768}.

All five are square-affine copies of the displayed witness. Indeed 3 is nonsquare and all ten pair differences of the witness are nonsquares, and transporting each ordered pair of its centers to (0,3) yields these same five normalized subsets. There are 953·(952/2)/4 = 113407 actual covering subsets in its orbit. Normalize a pair to (0,1) or (0,nonsquare) to exhaust all square-affine possibilities.

## Frobenius trace certificate

For distinct centers a_1,…,a_5, let t_S=p+1−#C_S(F_p), where C_S is the smooth projective model of y²=∏_(i∈S)(x−a_i); let C=Σ_i ∏_(j≠i)(1−χ(a_i−a_j)) with χ(0)=0. With L the number of completely uncovered sites,

    32L = p−15 + Σ_(|S|=3)t_S − Σ_(|S|=4)t_S + t_[5] − C.

Expansion of ∏(1−χ) proves this: the pair sums are −1; the monic degree-four curves each have two points at infinity, and odd degree curves have one. Subtract C because a marked root itself belongs to at least one rail. At the two Bolza covers every pair difference is nonsquare so C=80. The exact Frobenius traces are:

    p=569: cubic −26 (ten times); quartic +26 (five times); quintic −84.
    p=953: cubic −26 (twice), −58 (eight times);
           quartic +26 (once), +58 (four times); quintic −84.

In particular 938−516−258−84−80=0 at 953. The equality uses both the genus-two term and the marked-root correction; neither can be dropped.

[Hasse–Weil](https://math.ucr.edu/~res/math205B-2021/app2number-theory/weil-conjectures1949.pdf) bounds the elliptic traces by 2√p and the genus-two trace by 4√p. Thus 32L≥p−15−34√p−C. Here C≤80 always, and C≤16 when p≡3 mod 4, since two all-nonsquare marks would contradict χ(−1)=−1. This guarantees L>0 above 1339 for p≡1 mod 4 and above 1217 for p≡3 mod 4. In the Bolza family i exists only in the first parity, and up to square-affine equivalence its dilation has two choices. Directly looping over both choices at every prime p≡1 mod 4 through 1339 proves the exact Bolza-family maximum 953. The two genus-two traces happen to agree even though the cubic and quartic spectra change.

## Reproduction

Use the binary square indicator q, including q[0]=1. The following is a compact standalone replay for the shape cutoff and the 953 cover counts; unrestricted search can accelerate this same intersection test by choosing a canonical normalized triple. Loop on the two normalizations separately: using arbitrary scale would exchange squares with nonsquares and is not a valid symmetry.
~~~js
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const squares=p=>{const q=new Uint8Array(p);for(let i=0;i<p;i++)q[i*i%p]=1;return q;};
const uncovered=(p,q,A)=>Array.from({length:p},(_,x)=>x).filter(x=>A.every(a=>!q[(x-a+p)%p]));
let last=0;
for(let p=5;p<=1339;p+=4)if(prime(p)){
 const q=squares(p);let i=1,n=1;while(i*i%p!==p-1)i++;while(q[n])n++;
 for(const d of [1,n])if(!uncovered(p,q,[0,d,p-d,i*d%p,(p-i)*d%p]).length)last=p;
}
if(last!==953)throw Error(last);
const p=953,q=squares(p), W=Math.ceil(p/32), miss=[],hit=[];
for(let a=0;a<p;a++){miss.push(new Uint32Array(W));hit.push(new Uint32Array(W));}
for(let a=0;a<p;a++)for(let x=0;x<p;x++){
 if(q[(x-a+p)%p])hit[x][a>>5]|=1<<(a&31);
 else miss[a][x>>5]|=1<<(x&31);
}
const H=new Int16Array(p);
for(const b of [1,3]){
 const out=[];
 for(let c=1;c<p;c++)if(c!==b)for(let d=c+1;d<p;d++)if(d!==b){
  let k=0;
  for(let j=0;j<W;j++)for(let v=miss[0][j]&miss[b][j]&miss[c][j]&miss[d][j];v;){
   const z=v&-v;H[k++]=32*j+31-Math.clz32(z);v^=z;
  }
  if(!k)throw Error("unexpected four-rail cover");
  for(let j=d>>5;j<W;j++){
   let v=hit[H[0]][j];for(let i=1;i<k&&v;i++)v&=hit[H[i]][j];
   while(v){const z=v&-v,f=32*j+31-Math.clz32(z);if(f>d)out.push([0,b,c,d,f]);v^=z;}
  }
 }
 if(out.length!==(b===3?5:0))throw Error(JSON.stringify(out));
 console.log(out);
}
~~~

## Why only two elliptic reads are needed in the octahedral family

Suppose p≡1 mod 8 and χ(1+i)=1, with i²=−1. Then all finite pair differences in U={0,±1,±i} are squares: up to sign and i they are 1, 2, or 1+i. Scale U by a nonsquare to get C=80. For the resulting two representative *cubic* elliptic traces write T_o for the curve from the scaled {0,1,−1}, and T_a for that from the scaled {0,1,i}. Then the five-rail criterion itself collapses to

    32L = p−95 + 3T_o + 12T_a + t_[5].

To see why, take the four branch points of each elliptic curve (adjoining infinity in the cubic case). They are the complement of a pair in the six-point octahedron. Rotations are transitive on the three opposite pairs and on the twelve adjacent pairs separately. More is needed than an equality of j-invariants: we need identical twists over F_p. For the **unscaled** homogeneous binary forms, under z↦iz and z↦(z+1)/(z−1) the individual linear factors transform to other branch factors times squares. For the first generator the scalars are 1 or i, and for the second they belong, up to square sign, to {1,2,1±i}. Consequently within each pair type the curves are F_p-isomorphic. Scaling the finite marks by a nonsquare flips every **cubic** trace, since the associated factor on the equation is a nonsquare cube, but leaves every quartic trace unchanged. Hence in the alternating trace sum each of the three opposite complements contributes T_o and each of the twelve adjacent complements contributes T_a. At 953 this is 858+3(−26)+12(−58)−84=0. This is a marked Platonic symmetry, not a heuristic based on six points alone.
