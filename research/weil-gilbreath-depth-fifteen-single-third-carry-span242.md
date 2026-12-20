# Two depth-fifteen third-carry witnesses at span 242

Extend [the span-306 full mod-4 witness](https://github.com/eliottcassidy2000/math/blob/9c469857711c8abdf3075f83a551a394ad90e025/research/fermat-gilbreath-third-carry-all-mod4-one-slot.md). The shortest span found **through 100 million**, retaining exact apices 1 and 17, is **242**. There are two pairs at that span (different lower-ledger keys). Each pair has full agreement of the 17 named mod-4 prime residues and agreement of the four separate lower totals (linear, valuation zero, one and two) modulo 32. Exactly one of the nine valuation-three fold parities differs. No global optimality claim is made.

## Pair 1: slot (2,7), zero-based fold row and column

```
9535439 9535441 9535451 9535469 9535573 9535579 9535583 9535607 9535609 9535619 9535627 9535633 9535651 9535661 9535667 9535679 9535681
68328467 68328473 68328487 68328497 68328521 68328523 68328527 68328563 68328581 68328583 68328587 68328641 68328691 68328697 68328703 68328707 68328709
```
Common mod-4 word: `31311333133131331`. Common lower-residue key: (19,26,12,8). Common eligibility: `001101010`. The two top masks are `001101000` and `000101000`; the integer apices in the displayed order are 17 and 1.

## Pair 2: slot (6,5), zero-based fold row and column

```
41333651 41333657 41333659 41333701 41333711 41333717 41333723 41333741 41333753 41333777 41333791 41333837 41333839 41333843 41333849 41333891 41333893
92550011 92550013 92550019 92550041 92550043 92550053 92550071 92550077 92550089 92550113 92550119 92550149 92550151 92550167 92550169 92550251 92550253
```
Common mod-4 word: `31313131113133131`. Common lower-residue key: (19,10,28,24). Common eligibility: `000010011`. The two top masks are `000000010` and `000000000`; the integer apices in the displayed order are 1 and 17.


Trial division of every odd site in each interval verified the four exact consecutive lists. Independently compute signed difference D before the fold and propagate 2·max(0,−D) with its signed Pascal coefficient. For pair one the two full ledger vectors (L,V₀,V₁,V₂,V₃) are (-39853,93914,22604,-61464,-15184) and (-66957,118586,21068,-4664,-68032); for pair two they are (-112237,111274,-4708,5784,-112) and (-66893,94634,-27748,24,0). The sums give the apices without a modulo reduction.

## Bounded exclusion below 242

Sieve through 10⁸ (5,761,454 odd primes), compute the ledger of each entire 17-prime window of span at most 306, and retain only actual apices 1 and 17. Key by span, packed mod-4 word, and the four lower residues; attach the nine-bit top mask. For each window query the nine keys obtained by flipping exactly one top bit. Replacing a stored witness with the same key and same mask is unnecessary: at these two permitted apices they must have the same integer apex, since the key plus mask determines the apex mod 32. When a match is found, lower the span cutoff; any earlier occurrence of a smaller-span pair must already have been stored. The executable recurrence below checked 1,264,238 windows after the apex filter and moving span cutoff, using integer arithmetic throughout.

```js
const scan = function(N,maxSpan,exact){
let S=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!S[p>>1])for(let i=p*p;i<=N;i+=2*p)S[i>>1]=1;
let p=new Int32Array(Math.ceil(N/11)),n=0;for(let i=3;i<=N;i+=2)if(!S[i>>1])p[n++]=i;
let C=Array.from({length:17},(_,r)=>{let c=[1];for(let i=1;i<=r;i++)c.push(c[i-1]*(r-i+1)/i);return c});
let wires=[],spots=[];for(let w=14;w>=0;w--){let a=[];for(let i=0;i<=w;i++){let z=C[w][i],j=31-Math.clz32(z&-z);a.push([j,2*z*((w-i)&1?-1:1)]);if(j===3)spots.push([14-w,i]);}wires.push(a);}
let a=new Int32Array(16), V=new Int32Array(3);let map=new Map(), best=maxSpan+1,hits=[],count=0,lowest=Array(9).fill(null);
for(let k=0;k+16<n;k++){const span=p[k+16]-p[k];if(span>maxSpan||span>best)continue;let bits=0,L=0,m=0,z=0;
for(let j=0;j<=16;j++){bits=bits*2+((p[k+j]&2)>>>1);L+=((p[k+j]-p[k])/2)*C[16][j]*(j&1?-1:1);if(j<16)a[j]=(p[k+j+1]-p[k+j])/2;}
V.fill(0);
for(let w of wires)for(let j=0;j<w.length;j++){let d=a[j+1]-a[j],[v,c]=w[j];let u=Math.max(0,-d);if(v===3)m+=(u&1)<<z++;else V[v]+=c*u;a[j]=Math.abs(d);}
let apex=a[0];if(exact&&apex!==1&&apex!==17)continue;count++;
let key=(((((span*131072+bits)*32+(L&31))*16+((V[0]&31)>>1))*8+((V[1]&31)>>2))*4+((V[2]&31)>>3))*512;
for(let j=0;j<9;j++){let h=map.get(key+(m^(1<<j)));if(h!==undefined){let bef=h%64,ix=Math.floor(h/64);if(exact&&bef===apex)continue;let r={span,slot:spots[j],j,apices:[bef,apex],windows:[Array.from(p.slice(ix,ix+17)),Array.from(p.slice(k,k+17))],L,V:[...V],mask:m};if(!lowest[j]||lowest[j].span>span)lowest[j]=r;if(span<best){best=span;hits=[];}if(hits.length<12)hits.push(r);}}
if(!map.has(key+m))map.set(key+m,k*64+(apex&63));}
return {N,n,count,best,hits,lowest,map:map.size};
};
const r = scan(100000000,306,true);
if (r.best!==242 || r.hits.length!==2) throw Error("scan");
```

The [odd-site eligibility register](https://github.com/eliottcassidy2000/math/blob/a2f335e32b67181398a031108d2064f5d4c2cf88/research/weil-gilbreath-top-carry-eligibility-odd-site-register.md) separates an allowed odd input from the sign of that input at a named fold. The [all-precision fold ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md) keeps the four lower totals separate; adding them prematurely would change the search predicate. The [depth-seven sharp spans](https://github.com/eliottcassidy2000/math/blob/851ce55ca401280fd8cce47cfa60454800836679/research/lagrange-gilbreath-all-three-second-carry-global-minima.md) have a separate all-start wheel certificate, not established here at depth fifteen. These are interior consecutive-prime witnesses.
