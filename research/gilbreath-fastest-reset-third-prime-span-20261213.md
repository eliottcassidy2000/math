# Third smallest prime-admissible fastest Gilbreath reset span

Starting points: [Hardy's first two spans and forced valuations](https://github.com/eliottcassidy2000/math/commit/8b0bd7d0ea967b200395139f3e3346f298d8c52a) and the [older append-staircase wheel](https://github.com/eliottcassidy2000/math/commit/a81385fe24833f9b8a073fc3d09ce92c7884b452). Keep the reset cone and wheel as separate tests.

Let Q=2^k with k≥5. The first three *admissible* raw spans of k-step reset patterns are 2Q−2, 2Q+2, and **2Q+14**. Exactly two patterns attain the third: keep the descending dyadic half-gaps except that their final two entries (2,1) are replaced by either (2,9) or (6,5). Both actually occur on consecutive primes at cap 32. No consecutive prime packet has one of the intermediate spans excluded by the wheels below (a packet starting at 3 or 5 cannot have this first raw gap).

## Short-span exhaustiveness and wheel tests

The forced valuation at each slot makes that half-gap an odd positive multiple of its original dyadic height. Through excess half-span 8, only the last three slots may move: (4,2,1) becomes (4+8a,2+4b,1+2c) with a,b,c≥0 and 8a+4b+2c≤8. Label coordinates relative to the virtual center q = first prime +2Q. Unchanged coordinates are negatives of powers of 2.

- Excess 4 has tails (4,2,5) or (4,6,1). The last offset is respectively +6 or +6, so with at least two preceding unedited powers we cover every residue mod 3.
- Excess 6 has tails (4,2,7) or (4,6,3). The last offset is +10 in both; at least four unchanged powers cover the nonzero classes mod 5. Thus both are vetoed.
- At excess 8 the additional tails with (a,b,c)=(1,0,0) or (0,2,0) include offset +12, and again at least two old powers cover both nonzero classes mod 3. The remaining two tails (4,2,9) and (4,6,5) have new offsets +14 and (+4,+14), respectively. Every odd prime other than 7 still has zero missing. At 7 the unedited offsets occupy at most three residues since ord_7(2)=3; the additions use at most two more. At 2 all offsets have the same parity.

The admissible third-span patterns still realize the optimal midpoint clock: in (2,9) the last-edge marked input undergoes repeats of x↦|x−2|, so 9→7→5→3→1 and then remains 1. In (6,5) the altered penultimate input first folds around 4 to get 2, so all later penultimate cone entries are unchanged; the last input's first fold sends 5 to 1. Since k≥5 there are enough folds in both cases. Hardy's first two forms remain admissible and no other odd-multiple pattern has smaller span.

## Finite prime replay

Sieved all primes up to 20,000,000, scanned consecutive windows of six for each of the two raw gap words, and found exactly one of each under that cutoff:

- (32,16,8,4,18): 11649731, 11649763, 11649779, 11649787, 11649791, 11649809.
- (32,16,8,12,10): 3583871, 3583903, 3583919, 3583927, 3583939, 3583949.

The modular exclusions act on admissibility and give no growing-depth occurrence theorem. Both finite examples reset a local capped input, not the entire fixed prime wall.

```js
const primes=[2,3,5,7,11,13,17,19,23];
function apex(a){const w=[];while(a.length){w.push(a[0]);a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}return w;}
function tags(k,b){const old=Array.from({length:k},(_,i)=>2**(k-i-1));if(apex(b).some((x,j)=>x!==old[j]))return "no-reset";
 const A=[0];b.forEach(x=>A.push(A.at(-1)+2*x));
 return primes.find(q=>q<=k+1&&new Set(A.map(x=>x%q)).size===q)??"ok";}
const out=[];
for(let k=5;k<=24;k++){
 const d=Array.from({length:k},(_,i)=>2**(k-i-1));
 const T=[];
 for(let a=0;a<=1;a++)for(let b=0;b<=2;b++)for(let c=0;c<=4;c++){
  const e=8*a+4*b+2*c;if(e>8)continue;
  const h=[...d];h[k-3]+=8*a;h[k-2]+=4*b;h[k-1]+=2*c;
  const q=tags(k,h);T.push([e,a,b,c,q]);
 }
 const t=T.filter(x=>x[4]==="ok").map(x=>x.slice(0,4).join()).sort().join("|");
 if(t!=="0,0,0,0|2,0,0,1|8,0,0,4|8,0,1,2")throw Error([k,T]);
 if(k===5)out.push(T);
}
console.log(out);
```
