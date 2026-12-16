# A single missing tail residue can program the forbidden multipliers

The original Gilbreath template has a [primorial-or-double rule](https://github.com/eliottcassidy2000/math/blob/a2389986a6f724bf20b57d0539f4ad92f2a141e1/research/fermat-gilbreath-two-multiple-shift-fringe.md). The [six-entry counterexample](https://github.com/eliottcassidy2000/math/blob/f9ccf8365be648ea329bdde8a47906ca9148cbde/research/gilbreath-general-constant-tail-fringe-factor-two-not-universal.md) already shows that head length alone does not give factor two. The [named-hole card](https://github.com/eliottcassidy2000/abstract-structures/blob/0a0ed83fbe5fe97a4f97eaeb295e9da068359ba5/abstract-concepts/named-tail-holes-rational-fringe.md) suggests asking the inverse question: can the admissibility test realize *any* prescribed set of forbidden multipliers?

**Yes.** Let h≥2, and let p>h+1 be an odd prime with no prime in (p,p+h−2]. Set L=p+h−1 and let P be the product of the odd primes less than p. For every set S of at most h−1 **nonzero** residue classes mod p there is a strictly increasing nonnegative list b_0<…<b_h, followed by the constant offset b_h, such that the physical offsets
`2(ja + b_min(j,h)), 0≤j<L`
are locally admissible exactly when a=kP and k mod p is not in S. There are arbitrarily large allowed p for each h: take the prime immediately preceding an arbitrarily far-out composite run of length at least h−2. Such runs follow from the factorial construction.

In particular, the least shift can be **hP for every h**, by choosing S={1,…,h−1}. For any fixed template with this sole fringe, a safe zero slope and no head entry permanently supplying the hole at p, h is the sharp first-passing-multiplier bound. For a sparse example, h=5, p=7, P=15 and offsets b=(15,75,150,195,225; plateau 315) give precisely S={2,4,5,6}. The first and third multiples pass, the second and fourth fail. Translating the offsets to start at zero does not change admissibility.

## Proof

At every odd q<p, the tail has p−1 consecutive indices, so it covers every residue if q does not divide a. Hence P is forced. Once a=kP, require each b_j divisible by Q, the product of the odd primes through h+1. Then q≤h+1 sees just zero, and the remaining q<p see at most h+1 distinct residues, fewer than q. The physical offsets are even; parity therefore passes, and primes greater than L cannot be filled.

At p and nonzero k, the tail hits every normalized index except h−1, so head j<h fills the unique hole just when
`b_j−b_h ≡ (h−1−j)kP (mod p)`.
Set b_h=0 mod p and b_(h−1)=1 mod p; that last head position then contributes no slopes. Each of the h−1 other head positions prescribes *one* forbidden multiplier, by setting its right-hand side to a desired element of S. Repeat members of S if the set is smaller. If S is empty, put b_j=0 mod p at those h−1 positions, so each formal equation would require k=0 and hence is irrelevant. At k=0 the tail collapses to one residue and there are at most h+1 residues overall; it always passes. Because Q and p are coprime, the congruences mod Q and mod p can be lifted successively to strictly increasing nonnegative integers. Conversely each head position other than the last can ban at most one unit slope; the last bans all unit slopes or none. With the last head position barred from permanently supplying the hole, the first h positive multipliers are distinct at p and not all can fail. This proves the stated sharpness in the one-hole model.

This controls local offset admissibility only, not the size of a starting prime or the existence of any consecutive-prime packet. The construction changes the head; it does not change the factor-two result for the original one.

## Replay

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const fringe=(h,p)=>prime(p)&&p>h+1&&!Array.from({length:h-2},(_,i)=>p+i+1).some(prime);
function test(h,p,S) {
 if(!fringe(h,p))throw Error("fringe "+h);
 const lo=Array.from({length:p-3},(_,i)=>i+3).filter(q=>q%2&&prime(q));
 const prod=a=>a.reduce((x,q)=>x*BigInt(q),1n);
 const P=prod(lo),Q=prod(lo.filter(q=>q<=h+1)),bp=BigInt(p), H=[];
 let t=0n;
 for(let j=0;j<=h;j++){
   const r=j===h?0n:j===h-1?1n:BigInt((h-1-j)*S[j])*P%bp;
   while(t%bp!==r)t+=Q;
   H.push(t);t+=Q;
 }
 const L=p+h-1,B=[];
 for(let k=0;k<p;k++)for(const q of [...lo,p]){
   const b=BigInt(q),a=Number(BigInt(k)*P%b),V=H.map(x=>Number(x%b));
   if(new Set(Array.from({length:L},(_,j)=>(V[Math.min(j,h)]+j*a)%q)).size===q){
      if(q!==p)throw Error("small prime");B.push(k);break;
   }
 }
 if(B.join()!==[...S].sort((a,b)=>a-b).join())throw Error("wrong bad set");
 return [h,p,L,H.map(String),String(P),B];
}
for(let h=2;h<=11;h++){
  let p=h+2;while(!fringe(h,p))++p;
  test(h,p,Array.from({length:h-1},(_,i)=>i+1));
}
console.log(JSON.stringify(test(5,7,[2,4,5,6])));
```
