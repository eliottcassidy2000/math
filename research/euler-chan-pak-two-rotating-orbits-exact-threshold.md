# Two rotating seven-orbits cost at least 4,698,337 paths when they interact directly

The [single rotating-module frontier](https://github.com/eliottcassidy2000/math/blob/74e7574a196e066898e3178cda69bece11eb5af1/research/chan-pak-sevenfold-nonrigid-frontier-five-primes.md) excludes a *uniformly attached* Paley module from the prime lane by divisibility by 21. That obstruction disappears if two rotating Paley orbits interact: there is a strong fourteen-vertex tournament with exactly 7·2,163,467 paths, where 2,163,467 is prime and the action rotates both orbits.

For two seven-orbits under one element of order seven, number each orbit so that this element is simultaneous translation. On each orbit the allowed differences are any of the eight skew sets; across the two orbits the arcs are specified by a seven-bit difference mask. With a nonconstant cross mask, every vertex has both an incoming and outgoing cross arc, so the pair induces a strong tournament. The minimum possible count with a nonconstant cross mask is exactly **4,730,397**, The least prime quotient H/7 over these interacting pairs is 2,158,693. The Paley-pair witness below illustrates that the single-module divisibility obstruction does not extend to this setting.

## Keep the relative cyclic charts

It is not enough to put the two internal masks independently in canonical form: changing the cyclic generator on one orbit alone changes the simultaneous translation chart. The replay below fixes the first skew mask only, by a **common** unit, and keeps all eight options for the second; this includes relative orientations and both Paley signs. Translations of one orbit allow us to test just the least positive rotation of each cross mask.

```js
function H(a){
 const n=a.length,B=1<<n,D=new Float64Array(n*B);
 for(let i=0;i<n;i++)D[n*(1<<i)+i]=1;
 for(let s=1;s<B;s++)for(let i=0;i<n;i++){
 const q=D[n*s+i];if(!q)continue;
 for(let m=a[i]&~s;m;m&=m-1){const b=m&-m,j=31-Math.clz32(b);D[n*(s|b)+j]+=q;}
 }
 return D.slice(D.length-n).reduce((u,v)=>u+v,0);
}

let min=Infinity,bestPrime=Infinity,palWitness=false;
const skew=Array.from({length:8},(_,z)=>[1,2,3].map((d,i)=>(z>>i&1)?7-d:d));
function rotate(z){return ((z<<1)&127)|(z>>6);}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
for(const L of [[1,2,3],[1,2,4]])for(const R of skew)for(let z=1;z<127;z++){
 let least=z,v=z;for(let i=0;i<6;i++){v=rotate(v);least=Math.min(least,v);}if(z!==least)continue;
 const a=Array(14).fill(0);
 for(let i=0;i<7;i++)for(let j=0;j<7;j++){
  const d=(j-i+7)%7;
  if(L.includes(d))a[i]|=1<<j;
  if(R.includes(d))a[i+7]|=1<<(j+7);
  if(z>>d&1)a[i]|=1<<(j+7);else a[j+7]|=1<<i;
 }
 const h=H(a);
 if(h%7)throw Error("symmetry");
 min=Math.min(min,h);
 if(prime(h/7))bestPrime=Math.min(bestPrime,h/7);
 if(String(L)==="1,2,4"&&String(R)==="1,2,4"&&z===3)palWitness=h===7*2163467&&prime(h/7);
}
console.log({min,bestPrime,palWitness});
if(min!==4698337||bestPrime!==2158693||!palWitness)throw Error("threshold or witness");
```

For fixed n=14 all counts fit exactly in the 53-bit floating mantissa (each is at most 14!). The lower bound transfers to a larger tournament containing these orbits by insertion. It does not control configurations in which every pair of moved orbits has a constant cross mask; those admit a smaller directed quotient whose marked vertices stand for whole orbits.
