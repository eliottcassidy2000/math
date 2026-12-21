# Integer charges separate a Lucas seam on exactly 196,603 width-64 inputs

A refinement of the [single-probe classification](erdos-gilbreath-lucas-single-probe-fault-brittleness.md). The old result concerns queries returning just “is the charge one?” This note lets a query return the full minimum **unweighted** charge. These are local binary source-table results, not additional certified prime gaps.

## Seam formula

Let the source width be a power of two (P\ge4), and let (d) be a power of two with (4\le d\le P). Write (L=P/d), (a=P-d+1), and let (C_j(z)) be the minimum number of selected report columns with XOR equal to a length-(P) source (z). The two tables at distances (a,a+P) differ by exactly one generator. Nevertheless there can be many syndromes on which their *integer* charges differ.

Index the (P+1) edges of a path with exterior endpoints by (0,\dots,P), and its (P) internal vertices by (0,\dots,P-1), so a lift (v) has boundary (z_i=v_i\oplus v_{i+1}). The two edge lifts of (z) are complements. Choose the one with (v_0=1). The seam is the lane of edges with indices (0\bmod d). Let (A,B) be the numbers of all-zero and all-one lanes among the other (d-1) lanes. Then
```
C_a(z)-C_(a+P)(z) = 1  iff  the seam is all one and A-B >= 2;
                                 0  otherwise.
```

**Proof.** Lucas support at distance (a) consists of the pairs (rd,rd+1) for (0\le r<L); at (a+P) there are (2L) pairs. Each adjacent pair is the boundary of one path edge, including the single visible endpoint of an exterior edge. After translation and clipping to the window, each column is the boundary of a prefix or suffix of a single edge lane. A lane has (L) edges except the seam, which has (L+1). All proper nonempty prefixes and suffixes occur in either table; every full ordinary lane occurs in both, but the full seam occurs only in the wider table. For example, this follows by translating an (L)-term progression of step (d) through the observed positions in each lane; at width (L) it can cover the entire lane, but not at width (L+1). Doubling the progression adds that full lane and no further shape.

Each transition of a lane bit vector needs its own proper cut. If there is at least one transition, a prefix can be exchanged with its complementary suffix to toggle the constant offset at no cost. Thus the minimum is the transition count unless the lane is constant. A zero lane costs zero, an ordinary one lane costs one, and a one seam costs two in the short table versus one in the long table. Mixed seams are unaffected for both lifts. On an all-one seam, subtract the shared transition count and compare `min(B+2,A)` and `min(B+1,A)`, proving the test.

## Exact numbers and one common probe

For uniform (z), the (P) free edge bits under (v_0=1) are independent fair bits. With (q=2^{-L}), the seam is all one with probability (q); conditional on that event, (A-B) is a sum of (d-1) independent variables with probabilities (q,1-2q,q) on (-1,0,+1). Consequently the separation fraction is
```
q * sum_[k>=2] [X^k] (q/X + 1-2q + qX)^(d-1).
```
At (P=64,d=4) this is (3q^3-5q^4=196603/2^{64}). For growing dyadic (P) this is asymptotic to (3\cdot 2^{-3P/4}), giving an exponential lower bound on the number of independent uniform probes needed for a constant chance of separating this pair.

Moreover, at every such width, **every** probe separating the (d=4) pair also separates *all* the other listed pairs. Indeed the fine seam is all one, at least two of three ordinary fine lanes are all zero, and the remaining lane is either zero or mixed. A power-of-two coarsening to (D=4r) splits each fine lane into (r) sublanes. The coarse seam inherits ones, its other (r-1) fine-seam sublanes contribute (-(r-1)), the (2r) zero sublanes contribute (2r), and even charging (-r) for the remaining (r) sublanes leaves a difference of at least 1. In fact that last fine lane is not all one, so at least one of those (r) sublanes contributes at least zero, raising the bound to 2. This proves the inclusion. At width 64 these are the five one-membership-query pairs. The canonical mask is the boundary of the finest seam alone, hexadecimal `9999999999999999` in least-significant-bit-first convention. In particular this is **not** a claim that one integer probe identifies the whole table; it separates each of those five pairs.

## Exact replay

The independent reference decoder below folds the affine report kernel by opposite halves, as in the [weighted charge decoder](heraclitus-gilbreath-all-distance-weighted-pascal-decoder.md). It checks every syndrome at widths 4, 8, and 16 against the path-lane formula.

```js
function charge(j,z){const s=z.length;if(!j)return z.reduce((a,b)=>a+b,0);
let d=1,D=1;while(d<j)d*=2;while(D<s)D*=2;
const b=z.slice();for(let k=1,e=(D-j%D)%D;e;k*=2,e>>=1)if(e&1)for(let i=s-1;i>=k;i--)b[i]^=b[i-k];
let A=new Int16Array(d),B=new Int16Array(d);for(let i=0;i<j+s;i++){const x=i<j?0:b[i-j];A[i%d]+=x;B[i%d]+=1-x}
for(let a=j;;d/=2){if(a===0||a===d)return A.slice(0,d).reduce((v,x,i)=>v+(a?Math.min(x,B[i]):x),0);let h=d/2;for(let i=0;i<h;i++){const x=A[i],y=B[i],u=A[i+h],v=B[i+h];A[i]=a<=h?x+u:Math.min(x+u,y+v);B[i]=a<=h?y+v:Math.min(x+v,y+u)}if(a>h)a-=h;}}

function predict(P,d,z){const v=[1];for(const x of z)v.push(v.at(-1)^x);if(v.some((x,i)=>i%d===0&&x!==1))return 0;let D=0;for(let r=1;r<d;r++){const c=v.filter((_,i)=>i%d===r);D+=c.every(x=>!x)?1:c.every(x=>x)?-1:0;}return +(D>=2);}
let checked=0;
for(const P of [4,8,16])for(let d=4;d<=P;d*=2)
 for(let m=0;m<2**P;m++){
  const z=Array.from({length:P},(_,i)=>m>>i&1),j=P-d+1;
  if(charge(j,z)-charge(j+P,z)!==predict(P,d,z))throw Error([P,d,m]);
  checked++;
 }
if(checked!==197136)throw Error(checked);
const z=Array.from({length:64},(_,i)=>+(i%4===0||i%4===3));
for(let d=4;d<=64;d*=2)if(charge(65-d,z)-charge(129-d,z)!==1)throw Error(d);
```
