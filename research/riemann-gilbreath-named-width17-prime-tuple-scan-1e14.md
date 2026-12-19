# The named width-17 prime tuple has no realization through 10^14

This extends the search range for the *specific* admissible 18-prime tuple corresponding to half-gap word 12123132123313332 in [Erdős's width-17 target](https://github.com/eliottcassidy2000/math/blob/1954c3f5b3e13a4a776693a32372a2a70944dc45/research/gilbreath-literal-three-gap-alphabet-width-fifteen.md). Every prime realization above the wheel's small primes is automatically consecutive, by the existing omitted-position guard. This note does not re-test the other 57 width-16 candidates.

For starts at least 10^12 and endpoints at most 10^14, the eight start phases modulo 9,699,690 give 81,652,094 (phase,start) pairs. A segmented sieve *in the progression parameter* removes every intended-offset multiple of the primes 23 through 997, leaving 12 starts. Exact trial division rejects all 12. Of the surviving starts, the longest prime prefix has only two entries. The narrow join around 10^12 has no candidates in any phase. The earlier search covers the rest below 10^12. These bounds do not establish that this admissible pattern will never occur or improve the global [15,17] interval.

## Exact replay (JavaScript)

```js
const run=(N,lo)=>{
const M=9699690, R=[1696811,3048161,4759871,5600711,6621731,7312421,8333441,9684791],o=[0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72],Z=2**20;
const B=Math.floor(Math.sqrt(N)),s=new Uint8Array((B>>1)+1),P=[2];
for(let d=3;d*d<=B;d+=2)if(!s[d>>1])for(let x=d*d;x<=B;x+=2*d)s[x>>1]=1;
for(let x=3;x<=B;x+=2)if(!s[x>>1])P.push(x);
const F=P.filter(x=>x>=23&&x<=997).map(p=>{let i=1;while(i*M%p!==1)i++;return [p,i]});
const mask=new Uint8Array(Z);let starts=0,passes=0,maxPrefix=0,hits=[];
for(const r of R){
 const plans=F.map(([p,i])=>[p,[...new Set(o.map(z=>((p-(r+z)%p)*i)%p))]]);
 let L=Math.max(0,Math.ceil((lo-r)/M)),U=Math.floor((N-72-r)/M);
 for(let base=L;base<=U;base+=Z){
 let l=Math.min(Z,U-base+1);mask.fill(0,0,l);starts+=l;
 for(const [p,res] of plans){const q=base%p;for(const a of res){let x=a-q;if(x<0)x+=p;for(;x<l;x+=p)mask[x]=1;}}
 for(let j=0;j<l;j++)if(!mask[j]){passes++;const x=r+(base+j)*M;let k=0;outer:for(const z of o){const y=x+z;for(const p of P){if(p<1000)continue;if(p*p>y)break;if(y%p===0)break outer;}k++;}maxPrefix=Math.max(maxPrefix,k);if(k===18)hits.push(x);}
 }
}
return {lo,N,starts,passes,maxPrefix,hits};
};
const v=run(1e14,1e12);
if(v.starts!==81652094||v.passes!==12||v.maxPrefix!==2||v.hits.length)throw Error(JSON.stringify(v));
if(run(1e12+72,1e12-72).starts)throw Error("Join around 10^12");
console.log(v);
```

For each small p and CRT phase r, a prescribed offset z kills parameter k≡−(r+z)M⁻¹ mod p. Hence progression blocking is exact. Trial division uses all remaining primes through sqrt of each candidate at most 10^14, and JS Number arithmetic here only uses exact safe-integer starts, factors and products. The finite sieve costs are not a heuristic density estimate.
