# Prime 17 closes the unscaled two-sign inverse above depth 83

**FINITE-EXACT.** For the lightest positive maximally fragmented right driver (2^d+1,2^(d−1),…,2), any positive inverse with arbitrary top signs and at most two lower plus signs has depth at most 83 if all its labels are prime. The same ceiling applies if all its labels are units at 3,5,7,11,13,17. There is a positive depth-83 lift through this wheel, not an all-prime labeling. The bound is for this fixed unscaled family of interior windows, not for Gilbreath's leading wall.

We build on the [eight endless phases through 13](https://github.com/eliottcassidy2000/math/blob/6647c084a344ad35136a033f70a356b87de41e22/research/gilbreath-two-lower-signs-eight-infinite-13-wheel-phases.md), the [fully admissible depth-72 witness](https://github.com/eliottcassidy2000/math/blob/c45f3453c5613bdaa756a417815394c4bf09c527/research/gilbreath-two-lower-inverse-flips-admissible-depth-72.md), and the [actual consecutive-prime census with no lower signs](https://github.com/eliottcassidy2000/math/blob/bcea029437abd1d38da0b7afc033f4ec57e7a11b/research/hardy-gilbreath-minimum-inverse-consecutive-prime-census.md). That census and this all-depth exclusion have different sign scopes.

## Boundary exceptions and why prime 17 is decisive

Mark both labels of the first gap. Adding 17 gives modulus 255255 and power-of-two period 120. The residue state is (x,h,c,number of lower plus signs), where the top increment is ±(2^(d−j)+c), and a lower plus at row 1 adds 2^(d−j) to c after move j. The modular relaxation dies by move 111 in every phase. The first 13-wheel was exhausted by move 50 without lower flips and by 51 with at most one.

For d>83, the possible exception labels (3,5,7,11,13,17) all lie at the far left and initially can cost at most six transitions. If either lower plus is below row 1, the deeper-sign lemma in the linked 13-wheel proof forces it into the last five moves, with the other plus spent locally, so the first 50 moves would be entirely top-signed. The unit prefix is more than long enough to rule this out. In the row-1 model both pluses must occur by move 51 because the unit prefix survives at least 51 moves. The frozen excess is then at least 2^(d−51)>7. At the left end this makes the difference between any two consecutive half-gaps greater than 7. Three exception primes would have two consecutive half-gaps between 1 and 7, an impossibility. Hence at most two wheel exceptions can occur.

For d>83 the modular survey with d−3 unit moves leaves only d=88,89,95. The positive-integer replay kills 88 and 89 before move d−3. At d=95 the last one or two moves could land on small primes; checking their exact *residues* rules out either case even when positivity is relaxed on those final moves. The same replay verifies existence at depth 83 on the wheel, using initial residue 56293 and row-1 pluses at moves 4 and 5. Odd positive translates are available. Neither the wheel witness nor this exclusion determines the greatest fully admissible depth between the proved lower witness at 72 and the upper bound 83.

## Replay

```js
const M=255255,P=120,Mb=BigInt(M),small=[3,5,7,11,13,17],mod=x=>(x%M+M)%M;
const ok=Array.from({length:M},(_,x)=>small.every(p=>x%p)),units=[];
for(let x=0;x<M;x++)if(ok[x])units.push(x);
const pw=Array.from({length:P},(_,i)=>Number((1n<<BigInt(i))%Mb));
function move(S,D){
 const T=new Set();
 for(const z of S){const h=z%M,x=(z-h)/M;
  for(const u of [mod(h+D),mod(h-D)]){const y=mod(x-2*u);if(ok[y])T.add(y*M+u);}
 }
 return T;
}
function merge(mp,c,T){
 if(!T.size)return;
 if(!mp.has(c))mp.set(c,new Set(T));
 else for(const z of T)mp.get(c).add(z);
}
const death=[];
for(let phase=0;phase<P;phase++){
 const h=mod(pw[phase]+1);
 let B=[new Map([[0,new Set(units.filter(x=>ok[mod(x+2*h)]).map(x=>x*M+h))]]),new Map(),new Map()];
 for(let j=1;j<=111;j++){
  const D=pw[(phase-j%120+120)%120],T=[new Map(),new Map(),new Map()];
  for(let k=0;k<=2;k++)for(const[c,S]of B[k]){
   const v=mod(c+D),Z=move(S,v);merge(T[k],c,Z);if(k<2)merge(T[k+1],v,Z);
  }
  B=T;if(!B.some(S=>S.size)){death.push(j);break;}
 }
}
if(death.length!==120||Math.max(...death)!==111)throw Error("all phases");
const candidates=[];
for(let d=84;d<=114;d++)if(d-3<death[d%120])candidates.push(d);
if(candidates.join()!=="88,89,95")throw Error(candidates);

const bm=x=>Number((x%Mb+Mb)%Mb);
function positive(d){
 const H=(1n<<BigInt(d))+1n,h=bm(H),A=new Map(units.filter(x=>ok[mod(x+2*h)]).map(x=>[x*M+h,H]));
 let B=[new Map([[0n,A]]),new Map(),new Map()];const fin=[];
 function put(bank,c,z,v){
  if(!bank.has(c)) bank.set(c,new Map());
  const Q=bank.get(c);if(!Q.has(z)||Q.get(z)<v)Q.set(z,v);
 }
 for(let j=1;j<d;j++){
  const D=1n<<BigInt(d-j),T=[new Map(),new Map(),new Map()];
  for(let k=0;k<=2;k++)for(const[c,S]of B[k])for(const[z,f]of S){
   const x=(z-z%M)/M;
   for(const s of [-1n,1n]){
    const v=f+s*(D+c);if(v<=0n)continue;
    const h=bm(v),y=mod(x-2*h);if(!ok[y])continue;
    put(T[k],c,y*M+h,v);
    if(k<2&&j<d-1)put(T[k+1],c+D,y*M+h,v);
   }
  }
  B=T;if(j>=d-3)fin.push(B.flatMap(A=>[...A].flatMap(([c,Q])=>[...Q.keys()].map(z=>[bm(c),z%M,Math.floor(z/M)]))));
  if(!B.some(A=>A.size))break;
 }
 return fin;
}
if(positive(88).length||positive(89).length||positive(83).at(-1).length!==4)throw Error("positive");
const end=positive(95);
if(end.map(x=>x.length).join()!=="3,2,0")throw Error("95");
for(let q=0;q<2;q++)for(const[c,h,x]of end[q]){
 let X=[[x,h]];
 for(let j=93+q;j<=94;j++){
  const D=mod(2**(95-j)+c);
  X=X.flatMap(([x,h])=>[mod(h-D),mod(h+D)].map(u=>[mod(x-2*u),u])).filter(([x])=>small.includes(x));
 }
 if(X.length)throw Error("exception");
}
```

Why keeping the largest height in the positive pass is exact for its purpose: for a fixed exact c and fixed (x,h) residues, future legal signed increments are additive and independent of the integer h. A larger height preserves all move positivity and the same residues. The remaining special-prime test is a relaxed residue exclusion, so it cannot miss a smaller exact height.
