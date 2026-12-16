# A one-lie routing tag can use every available multiple

This extends the [three-multiple result](https://github.com/eliottcassidy2000/math/blob/7a2e62ecc6afdb765222795011bf43f4f2785ca0/research/gilbreath-close-prime-collar-exact-four-five-reads-all-sizes.md) and the [fourth-multiple result](https://github.com/eliottcassidy2000/math/blob/985be7ce33455663daacea51e7ef99d4e7f52618/research/fermat-gilbreath-prime-residue-fourth-multiple-sharp-tag.md). The fourth-multiple construction selects a fixed pair of multipliers. That restriction is unnecessary: one full residue identifies the only possible rival, so the next query can pick a multiplier specifically for that pair.

## Exact law

Let R be odd and let the input x be positive with prime endpoint R+2x. Accept exactly the endpoints in a finite set S of at least two odd primes above R. Set P=max S, k≥3, and L=lcm(1,...,k). Suppose L≤kP and every safe prime is larger than both k and kP/(k+1). At aperture kP, with at most one lie and no repeated modulus, the exact worst-case depths are:

- 4 adaptive reads if the half-gaps x_p=(p−R)/2 for p in S are pairwise distinct mod L (equivalently the endpoints are distinct mod 2L);
- 5 adaptive reads otherwise;
- 3|S| fixed reads.

The intervals imply S has diameter less than any member. Every legal modulus bears at most one safe prime, and any modulus bearing a safe a is ua with 1≤u≤k. The result uses full residue reports, not merely divisibility bits. A divisor T of L that separates the candidates also suffices as the first tag instead of L.

## Four reads

Call a residue report at qa an a-hit if the reported endpoint is zero mod a. On prime inputs an honest a-hit is possible only for a itself. Write s_p(q)=x_p mod q.

1. Read x mod L. If the tag names no safe a, any safe world has already spent the lie. Read x mod d for a default safe d; it names at most one candidate b (by the diameter bound). Accept only if b exists and both 2b and 3b hit. An unsafe prime cannot forge both hits.
2. If the tag names a, read x mod a. On a hit the only live safe world is a: any other safe world would need lies on both reports. Check 2a and 3a, accepting if one of them hits. If the report misses and does not name a rival by its full residue, a is again the only live safe world; require both additional a-hits.
3. Otherwise the report misses a and names a unique rival b. Each safe world has spent the lie: a on the second read and b on the first. Choose v≤k with s_a(v)≠s_b(v), which exists by the L-tag distinction. Read va. A reply s_a(va) must spend a lie for an unsafe world to match all reports so far: its a-hit contradicts the preceding miss at a. A reply s_b(va) likewise must spend a lie for an unsafe world: its v-tag contradicts the opening a-tag since v divides L. In the first case verify a with a fresh multiple (2a unless v=2, then 3a); in the second verify b with modulus b. All other replies reject.

The opening L contains no safe prime since every safe prime exceeds k. Thus all moduli on each path are distinct.

## Lower bounds and five-read fallback

A safe a has an unsafe prime twin on any finite collection of a-free moduli: prescribe the endpoint to equal a modulo twice their lcm and use Dirichlet. In particular, after two honest a-free replies there can be no successful depth-four continuation: a known safe world and a known unsafe twin cannot be distinguished with two remaining reads and one lie (answer the first as one and the second as the other). The same argument rules out depth three if the first read misses any safe prime. For a fixed bank every safe prime must divide at least three queried moduli, or the honest safe word and a Dirichlet twin differ at most twice and their one-lie balls meet. Taking a,2a,3a for each a attains that bound.

If a,b collide mod L, name a to be absent from the first modulus m₁ and answer truthfully for a. The second modulus has to bear a or the two-read twin argument applies. Reply to it as b. On the third query reply as b if it bears a, else as a. Mixed a-world and b-world moduli have gcd dividing some u≤k, so the three half-gap congruences agree on every overlap. In endpoint coordinates impose the resulting class modulo twice the lcm. The class is coprime to that modulus: an a-bearing query is answered as b and cannot bear b too, and all other queries are answered as a. An arbitrarily large unsafe prime therefore matches the three replies honestly. A safe world with at most one lie still matches them: b when the third modulus bears a, a otherwise. The unsafe world can match the safe fourth reply with its one lie.

For five reads, start with P and 2P. If their reductions mod P agree, that common value is truthful and names at most one safe candidate a. Reject if none; accept if a=P; otherwise certify by majority at a,2a,3a. If their reductions disagree, the lie is spent. Read 3P to recover the true residue mod P, then verify the unique candidate (if P, verification is immediate).

## Genuine prime-rooted separation from every fixed multiplier pair

For the actual absolute half-gap difference collar after 263, the safe endpoints are
`269,271,277,281,283,293,307,311,313,317`.
They collide modulo 24 (269,293), modulo 30 (277,307) and modulo 40 (271,311). These three cover all pair-lcm tests with multipliers ≤5. They are nevertheless distinct mod 120. Thus the exact budget drops from five at aperture 1268 to four at aperture 1585, where a fixed multiplier pair cannot supply an injective tag. The actual collar after 389 also separates full adaptive routing from every multiplier pair at k=6.

The replay checked 285,063 (root 263) and 442,618 (root 389) assignments of an arbitrary residue at a single query on an otherwise truthful path, for x≤2000 with prime endpoint. Replayed short circuits also enforce distinct queries and the aperture. This decides a finite list of prime candidates, not which prime is consecutive, and does not prove Gilbreath.

```js
function four(R,S,k,L,read) {
 const x=a=>(a-R)/2;
 const t=read(L),a=S.find(a=>x(a)%L===t);
 const hit=(s,p)=>(R+2*s)%p===0;
 if(!a){const d=S[0],y=read(d),b=S.find(p=>x(p)%d===y);return !!b&&hit(read(2*b),b)&&hit(read(3*b),b);}
 const y=read(a);
 if(hit(y,a))return hit(read(2*a),a)||hit(read(3*a),a);
 const b=S.find(p=>x(p)%a===y);
 if(!b)return hit(read(2*a),a)&&hit(read(3*a),a);
 const v=Array.from({length:k-1},(_,i)=>i+2).find(v=>x(a)%v!==x(b)%v);
 if(!v)throw Error("no tag");
 const z=read(v*a);
 if(z===x(a)%(v*a))return hit(read(a*(v===2?3:2)),a);
 if(z===x(b)%(v*a))return hit(read(b),b);
 return false;
}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function safe(root){
 const P=[];for(let p=3;p<=root;p+=2)if(prime(p))P.push(p);
 let v=P.slice(1).map((p,j)=>(p-P[j])/2),e=[];
 while(v.length){e.push(v.at(-1));v=v.slice(1).map((x,j)=>Math.abs(x-v[j]));}
 const B=1+e.reduce((s,x)=>s+x,0),S=[];
 for(let x=1;x<=B;x++)if(prime(root+2*x)&&e.reduce((j,y)=>Math.abs(j-y),x)<=1)S.push(root+2*x);
 return S;
}
for(const [k,r,expected] of [[5,263,285063],[6,389,442618]]){
 const S=safe(r),L=60;let replay=0;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const distinct=m=>new Set(S.map(a=>((a-r)/2)%m)).size===S.length;
 if(!distinct(L)||S[0]*(k+1)<=k*S.at(-1))throw Error("hypotheses");
 for(let u=1;u<k;u++)for(let v=u+1;v<=k;v++)if(distinct(u*v/gcd(u,v)))throw Error("fixed pair");
 for(let x=1;x<=2000;x++)if(prime(r+2*x)){
  const target=S.includes(r+2*x),q=[];
  if(four(r,S,k,L,m=>(q.push(m),x%m))!==target)throw Error("honest");
  for(let j=0;j<q.length;j++)for(let y=0;y<q[j];y++){
   let path=[];
   const f=four(r,S,k,L,m=>(path.push(m),path.length===j+1?y:x%m));
   if(f!==target||new Set(path).size!==path.length||path.length>4||Math.max(...path)>k*S.at(-1))throw Error("fault");
   replay++;
  }
 }
 if(replay!==expected)throw Error("census");
}
```
