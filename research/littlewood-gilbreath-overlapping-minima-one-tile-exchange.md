# Overlapping minimum full-wheel covers by one tile exchange

The [equal-ratio uniqueness and invasion results](https://github.com/eliottcassidy2000/math/blob/22c0b02f2183437ed5c11e066998998933a7f926/research/gilbreath-3617-overlapping-minimum-needs-three-invading-cosets.md) fix the prefix. Allowing its ratio to vary changes the picture: at 3617 there is an overlapping minimum of 451 full arms, with exactly one step outside the reference coset. Moreover a one-tile exchange works at infinitely many eighth-power tiling primes and is provably minimum on a positive-density subfamily. All results concern synthetic width-eight wheels.

## The first large tiling prime

At p=3617 set normalized C/K=2747 and use seam-relative coordinates. The canonical step coset is 865H, where H is the eighth-power subgroup, and the prefix covers the entire tile with step 865. Start with every tile in that coset except 865. Exchange the tile at d=1878 for the tile at f=939=d/2. The old tile's last four addresses 5d,6d,7d,8d are already in the prefix. The new tile supplies the other four, namely 1878,139,2017,278. Its remaining four contacts {939,1078,2817,2956} each already belong to a retained tile, so this is genuinely overlapping. The [all-ratio minimum](https://github.com/eliottcassidy2000/math/blob/9b99dbbf40d6115f5fa2732a93b8cbb87037885f/research/littlewood-gilbreath-all-ratio-wheel-minima-51-primes.md) certifies optimality. This does not construct a rival for C/K=1.

The witness is the *only* one-tile exchange at this prime if the reference tiling is the coset of the final full-block mark and that block's mark is nonzero. Indeed, for p>64 two distinct tiles meet in at most four residues: equal reduced ratios j/k between indices 1,…,8 modulo p must be equal over Q (cross products differ by less than 64). Then the number of coincidences is floor(8/max(numerator,denominator))≤4. Consequently the discarded tile must have at least four addresses in the stem. A candidate replacement is then among eight marks that hit any one of the discarded tile's surviving holes. The all-ratio scan does exactly these checks. It reports one exchange at p=3617, one at 5417, none at 6257, one at 7433, none at 15377, four at 17657, three at 21377, and none at 22193. It does not enumerate covers at larger exchange distance.

## An infinite family at normalized ratio −49/26

Multiply the chart by 26 for its modular description, so take formal C=−49 and K=26, and let p>648 have eight distinct eighth-power colors for 1,…,8. Its last full mark in backwards coordinates is b=−81. The eight other nonzero stem addresses, up to common sign, are
```
360, 383, 432, 455, 504, 527, 576, 599.
```
Take d=−72. The addresses 5d,…,8d are four of the eight displayed addresses. They are replaced in a cover by offering f=d/2=−36, which recovers d,2d,3d,4d. Exactly when 8/9 belongs to H, d belongs to the reference step coset bH. The replacement does not belong to the coset since 2 is not an eighth power at a tiling prime. The four newly hit odd multiples of −36 are not in the stem and not in the discarded tile; each was covered exactly once by a retained tile. These are exactly four double hits.

These formal negative coordinates are only a residue chart. Choose actual positive even C,K with that ratio mod p, C≡K≡1 mod 3, and 0<C<3K. Choose the actual full third letters by CRT mod 3 and p and lift until their marks exceed 2(C+5K). The [fixed-ratio isolation procedure](https://github.com/eliottcassidy2000/math/blob/321b7e08228542ddc50d983250a85069d761e5c9/research/gilbreath-width-eight-eighth-power-wheel-exact-obstruction-arity.md) makes every other wheel pass.

When the eight extra stem addresses are not all different in color, coset counts rule out an m−2 cover: the full stem tile already contributes one per color, and each new tile contributes one per color. This gives a sufficient condition for the overlapping m−1 cover to be minimum without any finite scan.

## Density of these sufficient conditions

Use the [Kummer mask calculation](https://github.com/eliottcassidy2000/math/blob/321b7e08228542ddc50d983250a85069d761e5c9/research/gilbreath-width-eight-eighth-power-wheel-exact-obstruction-arity.md) over Q(ζ₈). In additive character notation the base masks a,b,c,d on 2,3,5,7 satisfy a=2 or 6, b odd, and c,d are the two remaining odd colors besides b,a+b. Of those 16 masks, eight satisfy 3a−2b=0, or 8/9∈H. To read the other four extra stem addresses extend by the eighth roots of 383,455,527,599. Their classes are independent over the base Kummer subgroup: their valuations at the separate primes 383,13,17,599 isolate the four generators, since 455=5·7·13 and 527=17·31. Each of those primes is unramified in Q(ζ₈). Thus those four colors run independently over all eight values for each admissible base mask. The four colors already occupied by 5d,…,8d are distinct. Exactly 4! of the 8^4 assignments complete a permutation; all other assignments prove minimality. The conditions are stable under conjugation, which multiplies colors by a common odd unit. [Chebotarev, Serre §9.3](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=137) gives the density of this certified subfamily as **(1/1024)(1−4!/8^4)=509/524288**. This is the density of these sufficient conditions, not the density of all overlapping minima.

## Replay

```js
function pow(x,n,p){let a=1;for(;n;n=Math.floor(n/2),x=x*x%p)if(n%2)a=a*x%p;return a}
function family(H){
const S=new Uint8Array(H);for(let i=2;i*i<H;i++)if(!S[i])for(let j=i*i;j<H;j+=i)S[j]=1;
const Q=[];for(let p=25;p<H;p+=8)if(!S[p]&&new Set(Array.from({length:8},(_,i)=>pow(i+1,(p-1)/8,p))).size===8)Q.push(p);
return Q;
}
function swap(p) {
const m=(p-1)/8,I=Array.from({length:8},(_,i)=>pow(i+1,p-2,p)),Q=Array.from({length:8},(_,i)=>pow(i+1,m,p));
let max=0, hit=[],tab={}; 
for(let c=0;c<p;c++){
 const x0=(p-((c+5)%p))%p;if(!x0)continue;
 let x=0,arr=[0];for(let k=0;k<16;k++)arr.push(x=(x+c+(k<8?1-k%2:5))%p);
 const S=new Set(arr.map(y=>(y-x+p)%p));
 const A=new Map();
 const u=pow(x0,m,p),v=pow(u,p-2,p);
 for(const a of S){if(!a)continue;
 const i=Q.indexOf(pow(a,m,p)*v%p);if(i<0)throw Error("coset");
 const d=a*I[i]%p;if(d!==x0)A.set(d,(A.get(d)??0)+1);}
 for(const [d,b] of A){
 max=Math.max(max,b);tab[b]=(tab[b]??0)+1;
 if(b<4)continue;
 const holes=Array.from({length:8},(_,i)=>d*(i+1)%p).filter(a=>!S.has(a));
 if(!holes.length){hit.push([c,d,[],0]);continue;}
 for(const inv of I){const f=holes[0]*inv%p;if(f!==d&&pow(f,m,p)!==u&&holes.every(a=>Array.from({length:8},(_,i)=>f*(i+1)%p).includes(a))){hit.push([c,d,holes,f]);}}
 }
}
return [p,max,tab,hit];}
function replay(p,c,d,f){
const m=(p-1)/8,w=Array.from({length:8},(_,i)=>i+1),b=(p-c-5+p)%p,T=q=>w.map(j=>q*j%p);
let x=0,A=[0];for(let k=0;k<16;k++)A.push(x=(x+c+(k<8?1-k%2:5))%p);
const S=new Set(A.map(y=>(y-x+p)%p)),ref=[];
for(let j=1;j<p;j++)if(pow(j,m,p)===pow(b,m,p)&&j!==b)ref.push(j);
const B=ref.filter(j=>j!==d).concat([f]);
const h=new Uint8Array(p);for(const j of B)for(const y of T(j))h[y]++;
if(S.size!==17||ref.length!==m-1||!ref.includes(d)||ref.includes(f)||B.length!==m-1||h.some((v,j)=>!v&&!S.has(j)))throw Error("bad cover");
const doub=[...h.keys()].filter(j=>h[j]===2),holes=T(d).filter(j=>!S.has(j));
return [p,c,b,d,f,doub,holes,Array.from(S).filter(j=>j&&h[j]===0).sort((x,y)=>x-y)];
}
const P=[3617,5417,6257,7433,15377,17657,21377,22193];
if(String(P.map(p=>swap(p)[3].length))!=='1,1,0,1,0,4,3,0')throw Error('exchange census');
const R=replay(3617,2747,1878,939);
if(String(R[5])!=='939,1078,2817,2956'||String(R[6])!=='1878,139,2017,278')throw Error('witness');
const C=family(250000).filter(p=>{
 const m=(p-1)/8;
 return pow(8,m,p)===pow(9,m,p);
});
if(C.length!==22)throw Error('family census');
for(const p of C){
 const m=(p-1)/8, h=pow(26,p-2,p),a=(p-49*h%p)%p,d=(p-72*h%p)%p,f=(p-36*h%p)%p;
 if(new Set([360,383,432,455,504,527,576,599].map(n=>pow(n,m,p))).size===8)throw Error('balanced exception');
 if(replay(p,a,d,f)[5].length!==4)throw Error('overlap count');
}
```
