# Exact modular repair for the depth-118 parity aliases

Keep the [24-site short-append bank](https://github.com/eliottcassidy2000/abstract-structures/blob/cc6f2e6e381268feefb7aaab8b2fd1537739eb77/abstract-concepts/gilbreath-depth118-sharp-short-append-reduction-and-parity-alias.md). A trusted read gives all h individual driver parities. The integer to recover is B=Σc_j, the loss of the old giant, not the layout or the whole boundary. The same-parity positive budget differences are exactly

    h=4: 2,4,6,…,200;
    h=6: 2,4,6,…,274.

In particular **every intermediate obstruction occurs**, not merely the largest published parity alias. The hull enumeration below gives an actual pair for every difference, using only allowed offsets. For instance at h=6, the two placements (6,14,20,32,54,56) and (102,110,116,132,134,144) share parity word 110001 but give B=9 and 265, defeating even a mod-256 read.

## Sharp budgets

Write K=200 or 274. After the parity word and any number of clean scalar residue reads B mod m_i, B is identifiable exactly when lcm(2,m₁,…,m_j)>K. If that lcm is at most K it is itself an even difference on the list; if it is above K it cannot divide a positive difference. Consequently:

| marks | cheapest single modulus | cheapest power of two | minimum sum for two moduli | example |
|---|---:|---:|---:|---|
| 4 | 101 | 256 | 22 | 9 and 13 |
| 6 | 139 | 512 | 24 | 11 and 13 |

For a single modulus the least surviving odd choice satisfies 2m>K, and a lesser even modulus fails. For two moduli their product is at most floor((sum/2)²) and lcm(2,m₁,m₂) is at most twice that product. For four marks, any sum at most 20 fails by that bound. With sum 21 one modulus is even and the lcm is at most their product, still too small. For six marks any sum at most 23 gives an upper bound at most 264. The displayed pairs attain the bounds. Thus a pair of small odd reads recovers the integer budget much more cheaply than asking for more binary digits of a single total.

There is also an exact fault rule with the parity word trusted. With t wrong and e erased residue reports, every subset remaining after discarding 2t+e reports must have lcm with 2 greater than K. Otherwise some same-parity budgets differ by that lcm, leaving at most 2t+e disputed reports and hence a common corrupted transcript. Conversely the condition forces at least 2t+e+1 differing reports for any two candidate budgets. This prices the target budget, not reconstruction of the physical append, and assumes the synthetic 24-site bank rather than actual consecutive primes.

```js
const R=664613997892457936451903530140172290n;
const bank=[[2,1],[3,2],[5,3],[7,2],[11,4],[13,12],[17,4],[19,10],[23,10],[29,22],[31,22]];
const sites=Array.from({length:144},(_,i)=>i+1).filter(j=>bank.every(([p,m])=>(Number(R%BigInt(p))+j)%p!==m));
function by(h){
 const groups=new Map(),V=new Map();
 function go(A,l){if(A.length<h){for(let j=l;j<=sites.length-h+A.length;j++)go([...A,sites[j]],j+1);return;}
 let a=A.map((v,i)=>(v-(A[i-1]||0))/2),C=[];
 while(a.length){C.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 const B=C.reduce((s,x)=>s+x,0),key=C.map(x=>x&1).join('');
 if(!groups.has(key))groups.set(key,new Map);
 const c=groups.get(key);if(!c.has(B))c.set(B,A);
 const label=C.join(",");if(!V.has(label))V.set(label,{A,C,B,key});
 }
 go([],0);const bad=new Map;
 for(const [k,m] of groups)for(const [a,A] of m)for(const [b,B] of m)if(a<b&&!bad.has(b-a))bad.set(b-a,[k,a,b,A,B]);
 const safe=[];for(let m=2;m<=300;m++)if([...bad.keys()].every(d=>d%m!==0))safe.push(m);
 return {h,V,groups,bad,safe};
}
for(const [h,K,least] of [[4,200,101],[6,274,139]]){
 const a=by(h);
 if(a.bad.size!==K/2||a.safe[0]!==least)throw Error(h);
 for(let z=2;z<=K;z+=2)if(!a.bad.has(z))throw Error([h,z]);
}
```
