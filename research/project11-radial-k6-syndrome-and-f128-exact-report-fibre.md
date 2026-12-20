# The F32 syndrome is a complete K6, and one F128 report fiber has exact width 371

[Shannon's four-corner identity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/545b810673349de261e692df1ea8492307222859/research/shannon-project11-radial-four-corner-syndrome.md) isolates the missing zero-XOR count. Two exact results follow:

* In F32, the entire syndrome histogram is the pair-difference histogram of a **uniformly weighted K6**, plus a constant. This explains why all 480 palettes have the same read rather than just verifying that fact palette by palette.
* In F128, among **all** admissible radial palettes with successful-pair reports (1836,2200,1836), the optimal joint cost runs from **7644 to 8015** at its extrema. Exactly 24 palettes attain each end. The two reports Shannon compared lie within this same exact fiber. This is not a global F128 optimum.

## Polynomial-free fold of the F32 square census

For each binary coset make the parity mask of its four projective slope orbit labels, keeping only odd occurrences. The pinned colors give zero XOR in every square: the pinned square itself has the four labels, and any other coset meets a pinned direction either zero or two times. It cannot meet two distinct pinned directions, since the corresponding two binary linear equations would force the coset to be the pinned one. Thus an invariant square read depends only on the free-orbit parity mask. This is the private-hole step: a label occurring twice does not affect the four-corner syndrome, no matter how many raw incidences it occupies.

At F32, there are six free orbits, and admissibility makes the XOR of all six free colors zero. Every mask of size four can therefore be replaced by its complementary two-mask. The census reduces to **31 empty masks and 15 copies of every one of the fifteen unordered pairs**, with no other records. One can certify the 15 weights using only four pair types: the binary projective group acts freely and transitively on the six slope orbits. Its two- and three-cycles cannot act as nontrivial permutations within a five-cycle Frobenius orbit, and their fixed slopes are binary or in F4, not free slopes of F32. On pairs this regular group has orbit sizes 3,3,6,3 with representatives (2,3),(2,6),(2,7),(2,9) in the fixed slope order (2,3,6,7,8,9). Each representative has multiplicity 15 after folding a four-mask. The 31 empty masks include the pinned square and ten free two-pair squares for each of the three matchings. A direct square replay below supplies the representative counts without any palette search.

Hence, if n_a is the number of the six free orbits with label a, the zero syndrome count is 31+15Σ_a binom(n_a,2). Each nonzero label differences counts 15 times the number of pairs whose colors sum to that label. All admissible palettes have multiplicities (3,1,1,1) up to permutation, so their common histogram is (76,60,60,60). This is literally pair data on a derived six-vertex complete graph, unlike the original three translation reports. It is a small-size fold, not a general collapse of the four-corner register.

## Exact extremization within the F128 report fiber

By the [marked direction-count formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c94f3266bad3624b66e28d9b848357966aa683f0/research/heraclitus-project11-radial-pinned-translation-repair.md), trying the positive odd orbit multiplicities summing to 18 shows that the three labeled reports (1836,2200,1836) require exactly (5,3,7,3). The equality of the first and third reports does not introduce a second count vector. Thus this is the whole fiber, not a restricted local swap neighborhood. This keeps the actual face coverage rather than relaxing the four syndrome bins independently.

There are 294,053,760 such palettes. Encode the two color bits by subset masks A,B on the 18 free orbits. Then |A|=6, |A∩B|=3, |B∖A|=7. For each of the three nonzero characters, use a Walsh transform of the compressed parity-mask census to tabulate signed square sums W₁(A), W₂(B), W₃(A XOR B). The zero count is exactly

    (4096 + W₁(A) + W₂(B) + W₃(A XOR B))/4.

This applies the private-hole incidence idea, then the Chan–Pak-style fixed-report optimization, to realizable marked squares rather than a histogram relaxation. Exhaust the masks by choosing A, its three intersection bits and seven bits from its complement. The minimum zero count is 680 and the maximum 1422, each attained 24 times. The fixed pair reports give joint cost 7304+Z/2, hence the stated range of extrema. Witnesses in the slope order of Shannon's note are:

    low:  0 2 1 0 2 1 2 2 0 2 3 2 3 0 1 3 0 2
    high: 1 3 0 1 0 2 3 1 3 2 0 2 2 0 2 0 2 2

Their full syndrome profiles are (680,1064,1204,1148) and (1422,826,938,910); direct four-corner repair evaluation also gives 7644 and 8015 independently of the Walsh score. These two points differ by 371 edits with the three named reports identical.

## Replay

```js
function board(g,mod){
 const q=1<<g,mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&q)a^=mod;}return c};
 const pow=(a,n)=>{let b=1;for(;n;n>>=1,a=mul(a,a))if(n&1)b=mul(a,b);return b};
 const mark=new Int32Array(q).fill(-1),R=[];mark[0]=-2;mark[1]=-4;
 for(let s=2;s<q;s++)if(mark[s]===-1){let a=s;do{mark[a]=R.length;a=mul(a,a)}while(a!==s);R.push(s);}
 const inverse=Array.from({length:q},(_,a)=>a?pow(a,q-2):0);
 const sq=new Map(),terms=[];
 for(let x=0;x<q;x+=2)for(let y=0;y<q;y+=2){
   const v=[];let m=0,c=0;
   for(let i=0;i<4;i++){const a=x^(i&1),b=y^(i>>1),j=a?mark[mul(b,inverse[a])]:b?-3:-1;v.push(j);if(j<0)c^=-j-1;else m^=1<<j;}
   const k=m*4+c;sq.set(k,(sq.get(k)||0)+1);terms.push(v);
 }
 return {R,sq,terms,mark,mul,inverse};
}
function solveFibre(){
 const b=board(7,131),N=1<<18,all=N-1,pc=new Uint8Array(N),Ws=[];
 for(let x=1;x<N;x++)pc[x]=pc[x>>1]+(x&1);
 for(const j of [1,2,3]){
  const X=new Int32Array(N);
  for(const [c,n] of b.sq){const k=c>>2;X[k]+=pc[c&j]&1?-n:n;}
  for(let h=1;h<N;h*=2)for(let s=0;s<N;s+=2*h)for(let i=s;i<s+h;i++){const x=X[i],y=X[i+h];X[i]=x+y;X[i+h]=x-y;}
  Ws.push(X);
 }
 let min=1e10,max=-1e10,ml,MX,n1=0,n2=0,total=0;
 for(let A=0;A<N;A++)if(pc[A]===6){
  const J=[];for(let j=A;j;j=(j-1)&A)if(pc[j]===3)J.push(j);
  const Abar=A^all,c1=Ws[0][A]+4096;
  for(let h=Abar;h;h=(h-1)&Abar)if(pc[h]===7){
   total+=J.length;
   for(const j of J){
     const B=h|j,z=(c1+Ws[1][B]+Ws[2][A^B])/4;
     if(z<min){min=z;ml=[A,B];n1=0;}if(z===min)n1++;
     if(z>max){max=z;MX=[A,B];n2=0;}if(z===max)n2++;
   }
  }
 }
 const path=([a,b])=>Array.from({length:18},(_,i)=>((a>>i)&1)+2*((b>>i)&1));
 const good=(N,e)=>{const j=e===1?2:1;return 1+N[0]*(N[e]-1)+N[j]*N[j^e]};
 let fiber=[];
 for(let a=1;a<18;a+=2)for(let b=1;b<18-a;b+=2)for(let c=1;c<18-a-b;c+=2){
 const d=18-a-b-c,v=[7*a,7*b+1,7*c+1,7*d+1];
 if(d%2&&[1,2,3].map(e=>good(v,e)).join()==="1836,2200,1836")fiber.push([a,b,c,d]);
 }
 return {min,max,low:path(ml),high:path(MX),n1,n2,total,fiber};
}
const q=board(5,37),pairs=new Map;
for(const [k,n] of q.sq){
 let m=k>>2;if(k&3)throw Error("nonzero pinned offset");
 let p=m.toString(2).replaceAll("0","").length;
 if(p===4)m^=63;else if(p!==0&&p!==2)throw Error("bad mask");
 pairs.set(m,(pairs.get(m)||0)+n);
}
if(pairs.size!==16||pairs.get(0)!==31||[...pairs].some(([m,n])=>m&&n!==15))throw Error("K6");
const r=solveFibre();
if(r.min!==680||r.max!==1422||r.n1!==24||r.n2!==24||
 r.total!==294053760||JSON.stringify(r.fiber)!=="[[5,3,7,3]]")throw Error(JSON.stringify(r));
```

This is exact finite radial repair, not a claim about the degree of a repaired map, unrestricted optimal palettes, or integral descent.
