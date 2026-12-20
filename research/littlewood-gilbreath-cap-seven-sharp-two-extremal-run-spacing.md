# Two cap-seven extremal runs cannot start within 8,254,436,182

Use the full cap-seven odd alphabet of *full prime gaps* {2,6,10,14}. The known all-height admissible ceiling is [68 gaps, with 3,904 oriented words](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md). Their starts occupy [six forced classes modulo M=223,092,870](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md). Those classes alone would allow different chambers about 48.6 million apart. Keeping the *joint required prime marks* gives a much stronger all-height separation:

**Any two distinct actual starts of a 68-gap word in this alphabet are at least 8,254,436,182 apart.** This lower bound is sharp for a joint admissible arrangement and hence conditionally sharp for actual occurrences under Dickson. It does not assert that even a single 68-gap actual run is known. It is separate from [finite-height exclusions of a single extremal run](https://github.com/eliottcassidy2000/math/blob/9b1814425ef485e1a511a670cb0216c26bcdc385/research/hardy-gilbreath-cap-seven-68-excluded-through-1e23.md).

## How to combine different words instead of repeating just one

Suppose the two starts are in phases c_i,c_j. On translating the first into its standard phase, the second sits at c_j+qM, q≥0, so the separation is c_j−c_i+qM. The only positive phase differences ≤632 are 4 and 8. Those cannot occur for actual overlaps: if the later starting prime is inside the first run, it is one of its marked consecutive primes, and the two windows together would contain at least 69 consecutive gaps in the alphabet. All other admissible placements are disjoint. A direct trial check excludes all starts ≤137 (it suffices to read primes through 137+68·14), so actual primes in any tested pair exceed all sieve moduli.

For p>23, let H_p(w,c) denote the residues **not hit** by the marks of word w in phase c. Both words can avoid a common zero phase iff
```
H_p(w,c_i) ∩ (H_p(v,c_j)+qM) ≠ ∅ .
```
This retains all the internal marks, as in the [literal repeat wheel](https://github.com/eliottcassidy2000/math/blob/df59a6d2442d770785dd8433c52c7cfec0dfe33f/research/euclid-gilbreath-literal-repeat-wheel-runs.md), but allows a different second word and a large independent gap between the runs. The two conditions at p=29,31 depend only on q mod 899. In each of the six classes, the pair of missing-residue lists has just 10 or 11 distinct profiles; group identical profiles before counting compatible ordered pairs. The shortest non-overlapping placement allowed by those two primes alone is **5M=1,115,464,350**, and both placements at that distance fail the later tests.

The replay sorts the placements that survive 29 and 31 and refines by the other primes. The first 58 placement types fail, with their last eliminated shape pairs all killed by primes ≤47. The 59th type arrives at **37M−8=8,254,436,182**, and has **768** compatible ordered word pairs through all primes ≤137. This is below the next repetition of any q mod 899 that was not already tested: any additional 899M step yields a distance above the proposed minimum, even subtracting the full spread of the six phases. A 138-element union cannot cover a prime greater than 138, so the surviving pairs are jointly admissible.

## Witness at the exact separation

Use phases 35,612,371 and 8,290,048,553 relative to a common translation divisible by M. The following are half-gap strings, so multiply their digits by two to get full gaps. Their respective spans are 588 and 596.

```
33575157351537335753753757357515735315157573515757335153151335735373
73573357531533735753757357357515735315157573515757335153331335735373
```

For conditional actual realization, choose CRT compositeness guards for each skipped odd position **inside either of the two required intervals**. Give them distinct primes exceeding the whole combined span. Those guards miss every marked position and preserve admissibility of the required affine forms. Dickson gives arbitrarily large translates of this guarded pair. No guards outside the two windows are needed and no unconditional occurrence is inferred. This is the full-pattern conditional use, not the unconditional subselection theorem of [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003).

## Exact replay

A topological wheel regenerates the 3,904 words, then the joint-prime test evaluates every smaller phase placement. The six class sizes and the first surviving pair can also be checked independently of the word-ordering conventions.

```js
function frontier(){
const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),J=[23,29,31,37,41,43,47,53,59,61,67],A=Uint8Array.from({length:W},()=>1);
for(const p of P)for(let i=0;i<W;i+=p)A[i]=0;
const X=[1,3,5,7],B=new Uint8Array(W),D=new Uint16Array(W),H=new Int32Array(W);let h=0;
for(let i=0;i<W;i++)if(A[i])for(let g of X)if(A[(i+g)%W])B[(i+g)%W]++;
for(let i=0;i<W;i++)if(A[i]&&!B[i])H[h++]=i;
for(let i=0;i<h;i++)for(let g of X){const j=(H[i]+g)%W;if(A[j]&&!--B[j])H[h++]=j;}
if(h!==1658880)throw Error("topological count");
for(let i=h-1;i>=0;i--)for(let g of X){const j=(H[i]+g)%W;if(A[j])D[H[i]]=Math.max(D[H[i]],1+D[j]);}
const pow=J.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i))),full=J.map(p=>(1n<<BigInt(p))-1n),Wds=new Set();
function dfs(x,L,z,w,marks){
 if(!L){Wds.add(w);return;}
 for(let g of X){const j=(x+g)%W;if(!A[j]||D[j]<L-1)continue;
 const zz=z+g, m=marks.map((o,i)=>o|pow[i][zz%J[i]]);if(m.every((o,i)=>o!==full[i]))dfs(j,L-1,zz,w+g,m);
 }
}
for(let j=0;j<h;j++)if(D[H[j]]>=68)dfs(H[j],68,0,"",J.map(()=>1n));
if(Wds.size!==3904)throw Error("catalog count");
return [...Wds].sort();
}
function phases(W){
const ps=[2,3,5,7,11,13,17,19,23];let R=new Map();
for(const w of W){
const a=[...w].reduce((Z,h)=>(Z.push(Z.at(-1)+2*+h),Z),[0]);let c=0,M=1;
for(const p of ps){
 const mask=new Set(a.map(x=>(p-x%p)%p)),h=[...Array(p).keys()].filter(i=>!mask.has(i));
 if(h.length!==1)throw Error("phase choice");while(c%p!==h[0])c+=M;M*=p;
}if(!R.has(c))R.set(c,[]);R.get(c).push({w,a});
}
return [...R].sort((a,b)=>a[0]-b[0]);
}

function phaseDiff2(R){
const M=223092870,PP=[29,31],mod=(x,p)=>(x%p+p)%p;
const groups=R.map(([c,A])=>{let z=new Map();for(const w of A){
const h=PP.map(p=>{let s=new Set(w.a.map(x=>(c+x)%p));return Array.from({length:p},(_,i)=>i).filter(i=>!s.has(i));});
const k=h.map(a=>a.join()).join("|");if(!z.has(k))z.set(k,[h,0,w.w]);z.get(k)[1]++;}return [...z.values()];});
const cfg=[];
for(let i=0;i<R.length;i++)for(let j=0;j<R.length;j++){
 const count=new Int32Array(899);
 for(const [a,n,w] of groups[i])for(const [b,m,v] of groups[j]){
  const S=PP.map((p,k)=>new Set(a[k].flatMap(y=>b[k].map(x=>mod(y-x,p)))));
  for(let q=0;q<899;q++)if(S[0].has(q*M%29)&&S[1].has(q*M%31))count[q]+=n*m;
 }
 for(let q=0;q<899;q++)if(count[q]){let g=R[j][0]-R[i][0]+q*M;const ell=q+(g<=632?899:0);if(g<=632)g+=899*M;cfg.push([g,i,j,ell,count[q]]);}
}
cfg.sort((x,y)=>x[0]-y[0]);
return {groups:groups.map(x=>x.length),cfg};
}

function refine(R,C,limit=200){
const M=223092870, P=[];for(let p=2;p<=138;p++)if(P.every(q=>p%q))P.push(p);
const Q=P.filter(p=>p>23),F=Q.map(p=>(1n<<BigInt(p))-1n),B=Q.map(p=>Array.from({length:p},(_,j)=>1n<<BigInt(j)));
function masks(V,x){return V.map(({a,w})=>[w,Q.map((p,i)=>{let z=0n;for(const y of a)z|=B[i][(y+x)%p];return F[i]^z;})]);}
const A=R.map(([c,W])=>masks(W,c)),T=[];
for(const [D,i,j,q,count2] of C.slice(0,limit)){
 let h=Array(Q.length+1).fill(0),wit=null,count=0;
 const v=Q.map(p=>BigInt(q*M%p)),Bs=A[j].map(([w,b])=>[w,b.map((x,z)=>v[z]?(x<<v[z]&F[z])|(x>>(BigInt(Q[z])-v[z])):x)]);
 for(const [w,x] of A[i])for(const [v,y] of Bs)if((x[0]&y[0])&&(x[1]&y[1])){
  let c=2;while(c<Q.length&&(x[c]&y[c]))c++;h[c]++;
  if(c===Q.length){count++;if(!wit)wit=[w,v,R[i][0],R[j][0]+q*M];}
 }
 if(count2!==h.reduce((a,b)=>a+b))throw Error("two-prime count");
 T.push([D,i,j,q,count2,count,wit,h.slice(2,11)]);if(count)break;
}
return {T,Q};
}

const R=phases(frontier()), C=phaseDiff2(R), U=refine(R,C.cfg), tail=U.T.at(-1);
if(R.map(([c,A])=>c+":"+A.length).join()!=="35612363:832,35612371:832,84228701:288,138863537:288,187479907:832,187479911:832")throw Error("phases");
if(C.cfg[0][0]!==1115464350||U.T.length!==59||tail[0]!==8254436182||tail[5]!==768||U.T.slice(0,-1).some(r=>r[5]))throw Error("spacing");
const late=Math.max(...U.T.slice(0,-1).flatMap(r=>r[7].map((n,i)=>n?U.Q[i+2]:0)));
if(late!==47)throw Error("refinement cutoff");
const p=[];for(let n=2;n<=137+68*14;n++)if(p.every(q=>q*q>n||n%q))p.push(n);
for(let i=1;p[i]<=137;i++){
 let l=0;while(i+l+1<p.length&&[2,6,10,14].includes(p[i+l+1]-p[i+l]))l++;
 if(l>=68)throw Error("small start");
}
```
