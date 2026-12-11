# A highest-digit sieve cannot erase the two totient split channels with small primes

The grade-two 5-ray of [Ramanujan and Cauchy](https://github.com/eliottcassidy2000/math/commit/7e4f3b40538a2b67e505ebefaccca3ba547a6f7f) has an extra term from distinct positive i,j with i+j=a, where both 2*5^i+1 and 2*5^j+1 are prime. At grade three on the [13-ray](https://github.com/eliottcassidy2000/math/commit/2134e8d2c295f1d9a02d86c8b36b80884558af93), a distinct phenomenon uses the two different channels 6*13^i+1 and 4*13^j+1, even when whole-exponent flags are off.

**Finite-sieve barrier.** For every sufficiently large even a on the 5-ray, there is a split into distinct positive odd i and j such that neither candidate has a prime divisor <=3300. The same holds for the two indicated channels at every sufficiently large a=5 mod 27720 on the 13-ray; here i=3 mod 4 and j=2 mod 4. This is a result about a fixed finite sieve, not about the actual primality of the candidates or the exact size of either fiber.

## Read the highest digit, not the full period

For q not dividing the base b, the q-divisibility condition on 1+c*b^x is either empty or one residue class modulo ord_q(b). Impose the designated exponent classes first, using the combined modulus. Remove a row if it is contained in another row for the same endpoint. For i+j=a, every retained row now forbids one congruence on i: its residue is r for a left row and a-r for a right row.

For a prime l, suppose l^e is the highest l-power appearing in the remaining periods. If there are K endpoint rows whose periods contain l^e, and K<l, delete all those rows. To lift a solution of the reduced system, keep all its coordinates modulo the other prime powers unchanged and keep i modulo l^(e-1). There are l choices for digit e; each restored row forbids at most one, so one always works. The argument uses no assumption on a. In a symmetric bank a row counts twice, because its left and reflected right tests are distinct. Restoring all deleted rows in reverse order proves that the surviving system is feasible exactly when the original one is.

For the 5-ray, q=3 is automatically avoided when i,j are odd. There are 170 other nonempty rows before removing containments, 140 after, then 85 digit-deletion steps. Only q=641, forbidding i=55 or i=a-55 mod 64, remains. Of 32 odd classes, it leaves 30 or 31. For the 13-ray there are 187 rows across both endpoints, 183 after containment and 84 deletion steps. The five residual rows have common modulus 216:
- Left: 35 mod 36, 83 mod 108, 79 mod 108, 27 mod 216.
- Right: 150 mod 216.

For a=5 mod 27720, its image mod 216 is one of 5,77,149. In each case 43 of 54 classes i=3 mod 4 survive these five tests. In either problem take M to be the common period of all original rows and the initial parity restrictions. For each indicated a, the modular witness gives an i in [1,M] and one at i+M; at most one makes i=j, and a>2M gives a positive j for both. This handles the distinctness and positivity constraints without pretending that rough numbers are prime.

## Exact replay (Node.js)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,m)=>(x%m+m)%m;
function pp(n){
  const z=[];
  for(let p=2;p*p<=n;p++)if(n%p===0){
    let v=1;while(n%p===0){n/=p;v*=p;}z.push([p,v]);
  }
  if(n>1)z.push([n,n]);
  return z;
}
function bank(b,c,m0,r0,side,B=3300) {
  const R=[];
  for(let q=3;q<=B;q+=2){
    if(q===b||pp(q)[0][0]!==q)continue;
    let x=1,t=0,r=-1;
    do{if((1+c*x)%q===0)r=t;x=b*x%q;t++;}while(x!==1);
    if(r<0)continue;
    const m=m0*t/gcd(m0,t);
    for(let k=r0;k<m;k+=m0)if(k%t===r)R.push([q,m,k,side]);
  }
  return R;
}
function peel(A,weight){
  let R=A.filter(([q,t,r,c])=>!A.some(([s,u,v,d])=>
    c===d&&s!==q&&t%u===0&&r%u===v&&(t>u||q>s)));
  const clean=R.length;let steps=0;
  for(;;){
    const C=new Map();
    for(const [,t] of R)for(const [p,v] of pp(t)){
      if(p===2)continue;
      const old=C.get(p);
      if(!old||v>old[0])C.set(p,[v,weight]);
      else if(v===old[0])old[1]+=weight;
    }
    const best=[...C].filter(([p,[v,k]])=>k<p).sort((a,b)=>b[1][0]-a[1][0])[0];
    if(!best)break;
    const [p,[v,k]]=best;steps++;R=R.filter(([,t])=>t%v!==0);
  }
  return [A.length,clean,steps,R];
}
function ck(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));}
const F=peel(bank(5,2,2,1,0),2);
ck(F,[170,140,85,[[641,64,55,0]]]);
const G=peel([...bank(13,6,4,3,0),...bank(13,4,4,2,1)],1);
ck(G.slice(0,3),[187,183,84]);
ck(G[3].sort((a,b)=>a[0]-b[0]),[[19,36,35,0],[109,108,83,0],[163,108,79,0],[433,216,150,1],[1297,216,27,0]]);
for(const a of [5,77,149]){
  let n=0;for(let i=3;i<216;i+=4)if(G[3].every(([,t,r,s])=>mod(s?a-i:i,t)!==r))n++;
  ck(n,43);
}
```

The choice of state is deliberate: the [spatial Collatz model](https://github.com/eliottcassidy2000/math/commit/5d12a222a3392c032d25bfb7c0b8f1a6261d9d76) distinguishes a conditional residue model from integer claims; the [Apollonius parity cube](https://github.com/eliottcassidy2000/math/commit/0fe0607cc7c2fcbf96666ac516a37f1b59e9a207) suggests respecting the coordinatewise addresses; the [Lonely Runner wrap gap](https://github.com/eliottcassidy2000/math/commit/795fd851) suggests proving a hole in an entire cyclic fiber rather than finding one at a single target a.
