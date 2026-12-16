# Exact two-hit Pascal seam at width 16384

In the [same free-letter problem as widths 4096 and 8192](https://github.com/eliottcassidy2000/abstract-structures/blob/86ccf3e04d439b7f97f5b533405c6b6f5884e41c/concepts/guarded-computation/gilbreath-two-local-first-hits-exact-widths-4096-8192.md), the unique minimum largest gap at width 16384 is **2P+25795G**. Here P is the product of primes at most b+1, and G is the small-wheel scale divisor below. The third letter is 13, middle gap P, and the relative excess over 2P is below 10^-1456. The exact check rejects 2149 legal smaller scales. This is a synthetic wheel-admissible tuple, not a consecutive-prime claim.

The proof reduction is the same: any cap below 19P/8 forces middle gap P, third letter 13 and alternating last shape. A smaller cap must therefore also be on this rail. Let Q=P/G and t=K/G. The small-prime divisor G is precisely the product of primes ≤b+1 other than 3 where the normalized letter-13 tape (F=0,K=1) fills. Then check t>Q/8 in increasing order, omitting t=0 mod 3; t<Q/5 for positive filler. The first passing t is floor(Q/8)+3225. The resulting cap below 19P/8 validates the reduction.

For high primes, the replay memoizes each veto by the actual scale residue at that prime. It does not infer an oversized sweep from a partial scan. At the winner it rechecks the wheel at every relevant prime using the physical scale and middle gap rather than their normalized representatives after division by G.

```js
function primes(n){
 const a=new Uint8Array(n+1),r=[];
 for(let i=2;i<=n;i++)if(!a[i]){r.push(i);for(let j=i*i;j<=n;j+=i)a[j]=1;}
 return r;
}
function fills(b,p,F,K){
 let x=0,n=1;const s=new Uint8Array(p);s[0]=1;
 const m=y=>(y%p+p)%p,C=m(F-5*K),A=m(F-4*K),B=m(F+8*K);
 for(let j=0;j<3*b;j++){
  x+=j<b?(j%2?C:A):j<2*b?F:j%2?C:B;if(x>=p)x-=p;
  if(!s[x]){s[x]=1;if(++n===p)return true;}
 }
 return false;
}
const b=16384,e=25795n,S=primes(3*b+1),small=S.filter(p=>p<=b+1);
const prod=ps=>ps.reduce((x,p)=>x*BigInt(p),1n);
const P=prod(small),G=prod(small.filter(p=>p!==3&&fills(b,p,0,1))),Q=P/G,T=Q/8n+1n;
const H=S.filter(p=>p>b+1).map(p=>[p,Number(T%BigInt(p)),Number(Q%BigInt(p)),new Int8Array(p)]);
let win=null,rejected=0;
for(let j=0;j<=3224;j++){
 const t=T+BigInt(j);if(t%3n===0n)continue;
 if(H.every(([p,a,f,w])=>{const k=(a+j)%p;return (w[k]||(w[k]=fills(b,p,f,k)?-1:1))===1;})){win=t;break;}
 rejected++;
}
if(win===null||8n*win-Q!==e||rejected!==2149||5n*win>=Q||8n*(2n*Q+e)>=19n*Q||e*10n**1456n>=2n*Q)throw Error('minimum');
const K=G*win;
for(const p of S)if(fills(b,p,Number(P%BigInt(p)),Number(K%BigInt(p))))throw Error('winner at '+p);
```

## Extension: width 32,768

The same exhaustive search gives the unique cap **2P+542407G** at width 32,768, again with last letter 13. The winner is at `floor(Q/8)+67801`, and **45,200** smaller ternary-legal scales fail before it. Its relative excess over 2P is less than 10^-2788. The normalized high-wheel sieve and complete physical-parameter replay both pass the winner.

To replay this width, replace the three literals `b=16384,e=25795n`, `j<=3224`, and `rejected!==2149` in the code by `b=32768,e=542407n`, `j<=67800`, and `rejected!==45200`, respectively, and use exponent 2788 instead of 1456. The condition below the 19P/8 forcing cap stays the same, so no alternative letters, ratios or last masks have been left out.
