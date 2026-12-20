# The five-dimensional selector closes before the bivector test

[Gauss's full dimension-five patch census](https://github.com/eliottcassidy2000/absolute-shtuka/commit/6accacc95cd30e7e0bc8538d8cdfcd6f58621190) settles rigidity. This is an independent, smaller check in the [uniform proof's selector language](https://github.com/eliottcassidy2000/absolute-shtuka/commit/8e317afcf2f6744de3e6dee106917bc5d07e1458), continuing [Euler's dimension-five residual lemma](https://github.com/eliottcassidy2000/absolute-shtuka/commit/ad9838e9eee6e8309da812e951b25345dbd35fca). The nonzero affine offset is ruled out **without enumeration**. The zero-offset check reduces to 93 quintic and 21 mixed-type candidate pairs after the necessary rank filters. None covers even 27 points (full cover is 31).

## Setup

In \(W=\mathbb F_2^5\), take \(I,A,B,I+A,I+B,A+B\) invertible. Let \(D=I+A+B\). The eight formal sums of \(I,A,B\) are paired by adding \(D\), retaining duplicate labels if \(D=0\). For a selector \(Sx+b\) the agreement set labelled \(M\) is \(E_M=\{x:(S+M)x=b\}\). It is an affine flat or empty. Between labels in different pairs the difference is invertible. In particular their agreement sets meet only possibly at 0, and their direction spaces meet trivially. A full-dimensional agreement gives the conclusion; assume none exists.

## Nonzero affine offset: a coset occupancy proof

All \(E_M\) avoid zero. If all have dimension at most two, covering 31 points requires eight flats of size four, hence exactly one extra occurrence at a nonzero point. The XOR of the entire multiset is zero (each 2-flat has XOR zero), as is the XOR of all 31 points. This contradicts the extra occurrence.

Choose a largest \(E_M\) and set \(L=S+M\). For every label \(N\) outside its pair, in a coset \(Lx=y\) there is at most one agreement point: it must solve \((N+M)x=b+y\). No such point can lie in the coset \(y=b\), where the only possible solution is zero.

* If \(\dim E_M=4\), there are only two cosets and so the other six flats add at most six points. The largest pair covers at most 24: two distinct nonparallel hyperplanes meet in eight points, and complementary parallel hyperplanes cannot both avoid zero. If one flat is smaller, the same upper bound holds. Total at most 30.
* If \(\dim E_M=3\), the four cosets have size eight and are indexed by \(0,b,y,y+b\) with \(y\notin\{0,b\}\). The mate must give at least one point in the 0 coset and at least two in each of the latter two cosets, since each outside flat supplies at most one per coset. Its image under \(L\) is affine and meets three cosets, so it meets all four; its common occupancy is therefore exactly two (it contains at most eight points). To fill the \(y\) and \(y+b\) cosets, each of the six outside flats must meet both. Its projection is injective and is an affine space avoiding \(b\); having size at most three, it has size at most two. Hence none of those flats meets the 0 coset, which is then not covered.

This leaves no nonzero-offset selector.

## Linear selector: reduce to two rank-two maps

If the largest direction has dimension at most two, the coverage is at most 24 nonzero points. If it has dimension four, the largest pair contributes at most 23 and the other six at most one each, so the bound is 29. In the remaining dimension-three case, the mate must also have dimension three: otherwise at most \(7+3+6\cdot3=28\) points are covered. Two 3-spaces in dimension five meet in at least a line. Hence even with a 3-dimensional mate, covering 31 requires precisely the profile \(7+7-1+6\cdot3\): every other agreement space is 2-dimensional, with no nonzero overlaps in those three pairs.

Translate the selector by the largest label (this permutes its eight agreements). The new linear map \(L\) and \(R=L+D\) must both have rank 2. All \(L+P\) for \(P\) in the six named invertible differences must have rank 3. Fix \(A\). For \(P=I,A,I+A\), this is equivalent to \(LP^{-1}\) fixing the image \(V=\operatorname{im}L\) pointwise: \(\ker(L+P)\) has dimension two exactly when \(\{y:LP^{-1}y=y\}=V\). So enumerate the 155 planes with their canonical ordered basis, and the surjections onto each plane, keeping only these three tests. Then \(B=I+A+L+R\); enumerate rank-two \(R\), filter the remaining three direction ranks and the three transversality tests on \(B\), and count coverage directly. No Boolean patch rows are used.

The no-0/no-1 conjugacy classes of \(A\) are six quintics and two mixed types (irreducible quadratic plus cubic). As in Gauss's certificate these reduce to one of each. \(A\mapsto A+I\) keeps the list of sums by replacing a generator. \(A\mapsto A^{-1}\) comes from postcomposing the entire list by \(A^{-1}\) and interchanging the first two generators. Both preserve the selector cover test, including rank and offset type. The six Möbius maps act freely on the six quintic conjugacy classes: a fixed orbit would make an element of order 2 or 3 equal a commuting Frobenius power on a five-element orbit, forcing it to fix a degree-five root, which no nonidentity binary Möbius map can do. Reciprocity exchanges the two mixed classes.

| A (column codes) | Eligible L | After three further rank tests | After transversality | Nonzero coverage |
|---|---:|---:|---:|---|
| 2,4,8,16,5 | 31 | 961 | 93 | 31 cover 16; 62 cover 26 |
| 2,3,8,16,12 | 21 | 441 | 21 | 21 cover 16 |

The 26 cases distinguish 2-adic support from the rank profile. Even with all eight required dimensions, the duplicate marks can remove five points from the candidate partition. Thus every affine selector globalizes. Euler's residual proof applies for \(D\ne0\); for \(D=0\) change poles as in the uniform proof. Its \(A^2+A+I=0\) alternative is impossible in odd dimension, since it would turn \(W\) into an \(\mathbb F_4\)-space. This gives the same classification as the patch census by testing a different and much smaller object.

## Archive transfers

The [rooted tournament overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3892ebc2c31225c518c810a7a833eae3430d3763/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md) suggests distinguishing within-pair clashes from clean cross-pair contacts. The [marked Collatz first-hit budget](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) suggests keeping the blocked coset named throughout, not just the total count. The [wired tensor square/hexagon comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) suggests pricing occupancy inside each coset rather than adding locally available capacities. The exact transfers are the disjoint-pair condition, the excluded coset \(y=b\), and the forced two-read occupancy, respectively.

## Replay (JavaScript)

```js

const I=[1,2,4,8,16],X=(A,B)=>A.map((x,i)=>x^B[i]),m=(A,s)=>A.reduce((a,x,i)=>a^((s>>i&1)?x:0),0),table=A=>Array.from({length:32},(_,s)=>m(A,s)), inv=A=>{const f=table(A);if(new Set(f).size!==32)return null;return Array.from({length:32},(_,x)=>f.indexOf(x))},rank=t=>Math.log2(new Set(t).size);
const As=[[2,4,8,16,5],[2,3,8,16,12]];
const masters=[];
for(const A of As){const ia=inv(A),ib=inv(X(A,I));if(!ia||!ib)continue;const good=[];for(let aa=1;aa<32;aa++)for(let bb=aa+1;bb<32;bb++){const cc=aa^bb;if(cc<bb)continue;
 for(let z=0;z<1024;z++){const a=z&31,b=z>>5;if(!a||!b||a===b)continue;const parity=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1};const L=Array.from({length:32},(_,s)=>(parity(a&s)?aa:0)^(parity(b&s)?bb:0));if([aa,bb].every(y=>L[y]===y&&L[ia[y]]===y&&L[ib[y]]===y))good.push({aa,bb,L});}
}masters.push({A,good});}

const pack=A=>A.reduce((z,x,i)=>z|(x<<(5*i)),0), unpack=z=>I.map((_,i)=>(z>>(5*i))&31);
const rp=[];for(let a=1;a<32;a++) for(let b=a+1;b<32;b++){if((a^b)<b)continue;for(let aa=1;aa<32;aa++)for(let bb=1;bb<32;bb++){if(aa===bb)continue;let z=0;for(let i=0;i<5;i++)z|=(((a>>i&1)?aa:0)^((b>>i&1)?bb:0))<<(5*i);rp.push(z);}}
const rk=z=>{let n=0;let a=0,b=0,c=0,d=0,e=0;for(let j=0;j<5;j++,z>>=5){let x=z&31;if(x&16){if(!a){a=x;n++;continue;}x^=a;}if(x&8){if(!b){b=x;n++;continue;}x^=b;}if(x&4){if(!c){c=x;n++;continue;}x^=c;}if(x&2){if(!d){d=x;n++;continue;}x^=d;}if(x&1&&!e){e=x;n++;}}return n;};
const ans=[];
for(const {A,good} of masters){const ii=pack(I),aa=pack(A);const counts=[0,0,0,0], hist={},bs={};let nc=0;
for(const {L} of good){const l=pack(I.map(i=>L[i]));
for(const r of rp){ const b=ii^aa^l^r;
if(rk(l^b)!==3)continue;counts[0]++;
if(rk(l^b^ii)!==3)continue;counts[1]++;
if(rk(l^b^aa)!==3)continue;counts[2]++;
if(rk(b)!==5||rk(b^ii)!==5||rk(b^aa)!==5)continue;counts[3]++;
const U=unpack(b);
if(I.some(i=>m(A,m(U,i))!==m(U,m(A,i))))nc++;
const T=[0,ii,aa,b,ii^aa,ii^b,aa^b,ii^aa^b].map(x=>table(unpack(x^l)));
const cov=Array.from({length:31},(_,i)=>i+1).filter(s=>T.some(t=>t[s]===0)).length;hist[cov]=(hist[cov]??0)+1;
}}
ans.push([A,good.length,counts,hist,nc]);
}
console.log(JSON.stringify([ans,rp.length]));

```
