# Sharp span barrier and 500-million prime census for capped five-site collisions

Let m≥8 be divisible by four. Compare positive four-half-gap words congruent coordinatewise modulo m, with penultimate rows in {0,2}² and opposite apices. The corresponding prime-site modulus is M=2m. The larger physical span is at least **2M**, sharp over integer tapes. At power-of-two moduli the larger span on five primes greater than 3 is at least **2M+4**. Separately, a scan through 500,000,000 finds no capped five-prime collision mod 128 or 256. The latter is a finite exclusion, not a prime nonexistence theorem.

## Why span matters

Write the first differences h₀,h₁,h₂. Successive entries differ by 0 or 2, so these heights all have the same parity. If they are even, their residues mod 4 are unaffected by the three comparison signs. In congruent capped words the penultimate values, either 0 or 2, then agree exactly. For an opposite-apex pair the first differences are therefore odd; the raw parities alternate, and the half-apex is the inequality flag between h₀ and h₂ mod 4. The middle sign cancels.

Some half-gap W must exceed m, because otherwise both words are uniquely determined by their residues among 1 through m. Choose a word with maximal half-gap W≥m+1. Split it into its two outer pairs. The pair that contains W contributes exactly 2W minus its first-difference height. The other pair contributes at least its height plus two. Since |h₀−h₂|≤4, the sum S of half-gaps is at least 2W−2≥2m. If the wide word has apex 2, |h₀−h₂|=2, and S≥2W≥2m+2. Multiplication by two gives the physical spans. The pair (m/2−2,1,m/2,1), (m/2−2,1,m/2,m+1) attains the formal bound: its penultimate rows are (2,0) and (2,2).

## Why equality is impossible on primes above 3

For S=2m, equality forces W=m+1, the other pair to have smaller entry one, and the maximal pair's difference to exceed the other by four. Reverse if necessary so W lies in (z,w). With B=|x−y| we have |z−w|=B+4 and |y−z|=B+2.

- If w=W, z=W−B−4. With y=1 this gives z=B+3 and B=m/2−3. With y=B+1 it gives z=2B+3 and 3B=m−6, impossible when m is a power of two.
- If z=W, the choice y=1 gives B=m−2 and forces w<1. With y=B+1 it gives B=m/2−1.

Thus with a=m/2 the equality shapes up to reversal are (a−2,1,a,m+1) and (1,a,m+1,a−2). Their cumulative half-offsets are (0,a−2,a−1,2a−1,4a) and (0,1,a+1,3a+2,4a). For either a≡1 or −1 mod 3 each list covers all three classes. Doubling and translating preserve this coverage, ruling out five primes above 3. S is even because the raw parities alternate, so the next possible span is at least 2M+4. No prime existence claim is made at that next span.

## Census and related tests

The odd-only segmented sieve streamed 26,355,866 odd primes up to 500,000,000 and found 1,050,852 eligible capped windows (all five primes within the cutoff). Neither modulus gave opposite apices. As a calibration, changing the first modulus to 64 and running through 32,000,000 recovered the [known mod-64 pair](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc) with last primes 16,897,627 and 30,821,467. A finer power-of-two match would also match mod 256.

The [48-key signed-difference filter](https://github.com/eliottcassidy2000/math/commit/07d88b11ac946e49fb86a1d6a9e57e37bdb540c9) can be applied before retaining any keys, and the span bound can be applied to the wrapped representative. The formal lower bound, finite sieve, and conditional Dickson construction address different questions; none controls the prime-3 apex.

```js
function scan(limit){
 const root=Math.floor(Math.sqrt(limit)),bp=[];
 for(let p=3;p<=root;p+=2){let yes=true;for(const q of bp){if(q*q>p)break;if(p%q===0){yes=false;break;}}if(yes)bp.push(p);}
 const prior=new Map(),fine=new Map(),hit={};let eligible=0,all=0,a=0,b=0,c=0,d=0;
 const SIZE=1<<19,bits=new Uint8Array(SIZE);
 for(let start=3;start<=limit;start+=2*SIZE){
  const n=Math.min(SIZE,Math.floor((limit-start)/2)+1),last=start+2*(n-1);bits.fill(0);
  for(const q of bp){if(q*q>last)break;let f=Math.max(q*q,Math.ceil(start/q)*q);if((f&1)===0)f+=q;for(let j=(f-start)/2;j<n;j+=q)bits[j]=1;}
  for(let j=0;j<n;j++)if(!bits[j]){
   const e=start+2*j;all++;
   if(a){
    const x=(b-a)/2,y=(c-b)/2,z=(d-c)/2,w=(e-d)/2;
    const v0=Math.abs(x-y),v1=Math.abs(y-z),v2=Math.abs(z-w);
    const m0=Math.abs(v0-v1),m1=Math.abs(v1-v2);
    if((m0===0||m0===2)&&(m1===0||m1===2)){
     eligible++;
     const val=m0!==m1?a:-a;
     if(!hit[128]){const key=(((((a>>1)&63)*64+((b>>1)&63))*64+((c>>1)&63))*64+((d>>1)&63))*64+((e>>1)&63),old=prior.get(key);
      if(old!==undefined&&((old>0)!==(val>0))){hit[128]=[old,val,e,eligible];prior.clear();}
      else if(old===undefined)prior.set(key,val);
     }
     if(!hit[256]){const key=(((((a>>1)&127)*128+((b>>1)&127))*128+((c>>1)&127))*128+((d>>1)&127))*128+((e>>1)&127),old=fine.get(key);
      if(old!==undefined&&((old>0)!==(val>0))){hit[256]=[old,val,e,eligible];fine.clear();}
      else if(old===undefined)fine.set(key,val);
     }
    }
   }
   a=b;b=c;c=d;d=e;
  }
 }
 function recover(s){let x=Math.abs(s),arr=[];while(arr.length<5){if(bp.every(q=>q*q>x||x%q!==0))arr.push(x);x+=2;}return arr;}
 for(const v of Object.keys(hit))hit[v].push(recover(hit[v][0]),recover(hit[v][1]));
 return {limit,all,eligible,hit};
}
console.log(scan(500000000));
```
