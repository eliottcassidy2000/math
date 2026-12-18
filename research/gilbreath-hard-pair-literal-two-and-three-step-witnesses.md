# A literal two-step shared continuation of the Gilbreath hard pair

The [100-million audit](https://github.com/eliottcassidy2000/math/blob/1198c275ecd26103abb437c482d84c7f2ff6c4e3/research/gilbreath-hard-pair-complete-small-prime-exception.md) found no pair sharing two next actual half-gaps. The first does exist. These two rows are actual consecutive primes:

    A: 124716071,124716073,124716077,124716079,124716083,124716089,124716091,124716103,124716121,124716139
    B:  34456327, 34456333, 34456337, 34456339, 34456343, 34456349, 34456351, 34456363, 34456381, 34456393

Their original six half-gaps are (1,2,1,2,3,1) and (3,2,1,2,3,1). The next two half-gaps on each are **(6,9)**; then they split into 9 and 6. Thus this does not realize an alternating odd-first continuation or the nine-step separator. It is a literal witness beyond the single-step range, and the full interval checks rule out skipped primes. After the two common appends the current states are (4,4,0,0,0,1) and (6,2,0,0,0,1), so they have not merged internally.

## Direct verification independent of the sieve

```js
const rows=[
 [124716071,124716073,124716077,124716079,124716083,124716089,124716091,124716103,124716121,124716139],
 [34456327,34456333,34456337,34456339,34456343,34456349,34456351,34456363,34456381,34456393]
];
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true}
for(const a of rows){
 const b=[];for(let x=a[0];x<=a.at(-1);x++)if(prime(x))b.push(x);
 if(String(a)!==String(b))throw Error("consecutiveness");
}
```

The separation, B-start minus A-start, is −90,259,744. It is movable in the admissibility sense at length two: the union's occupied residue counts at p=2,3,5,7,11,13,17 are 1,2,4,6,9,11,14. This stands in contrast to the [old spacing 44,246 pinned at 11](https://github.com/eliottcassidy2000/math/blob/fa2b067c157442bc1b60fd24fbf585bd5b90102f/research/gilbreath-hard-pair-original-spacing-pinned-by-eleven.md).

## Three common appends and the billion-site census

A second A occurrence starts at **531,885,701**. Its next primes are 531885703, 531885707, 531885709, 531885713, 531885719, 531885721, 531885733, 531885751, 531885763, 531885769. Pair it with the B row above, whose next prime after 34456393 is 34456397. This time the shared continuation is **(6,9,6)**, and the fourth half-gaps are 3 and 2. Verify both longer lists with the same trial-division test.

A segmented odd sieve through 10^9 found 54 A and 73 B occurrences, all with three following gaps present. Among these, 22 pairs share two appends; eight of the 22 begin odd then even. The two examples above are the earliest witnesses for their respective lengths when ordered by the larger endpoint of the paired extended windows. An initially matched length-three continuation need not retain the same spacing as the first length-two witness.

```js
const N=1e9,B=1<<22,Q=32000,small=new Uint8Array(Q),pr=[];
for(let p=3;p<Q;p+=2)if(!small[p]){
 pr.push(p);if(p*p<Q)for(let j=p*p;j<Q;j+=2*p)small[j]=1;
}
const enc=w=>w.reduce((a,x)=>(a*4+x)&4095,0);
const ids=[enc([1,2,1,2,3,1]),enc([3,2,1,2,3,1])];
let old=0, code=0, ring=Array(8), i=0, pending=[];
const maps=[new Map(),new Map()], counts=[0,0];
let first=null,three=null,hits=0,alt=0;
for(let lo=3;lo<=N;lo+=2*B){
 const L=Math.min(B,Math.floor((N-lo)/2)+1),s=new Uint8Array(L),hi=lo+2*(L-1);
 for(const p of pr){
  if(p*p>hi)break;
  let x=Math.max(p*p,Math.ceil(lo/p)*p);if(x%2===0)x+=p;
  for(let j=(x-lo)/2;j<L;j+=p)s[j]=1;
 }
 for(let j=0;j<L;j++)if(!s[j]){
  const p=lo+2*j;
  if(old){
   const h=(p-old)/2;
   for(let z=pending.length-1;z>=0;z--){
    const v=pending[z];v.w.push(h);
    if(v.w.length===3){
     pending.splice(z,1);
     const k=v.w.slice(0,2).join(","),u=maps[1-v.t].get(k)??[];
     for(const a of u){
      hits++;if(v.w[0]%2===1&&v.w[1]%2===0)alt++;
      // The third endpoint is the current p. Sort the two-step
      // matches using their own endpoints, not by completion of step three.
      const end2=Math.max(p-2*v.w[2],a.end2);
      if(!first||end2<first.end2)first={v,a,end2};
      if(!three&&a.w[2]===v.w[2])three={v,a};
     }
     v.end2=p-2*v.w[2];
     if(!maps[v.t].has(k))maps[v.t].set(k,[]);
     maps[v.t].get(k).push(v);counts[v.t]++;
    }
   }
   code=((code<<2)+(h<=3?h:0))&4095;ring[i%8]=old;i++;
   if(code===ids[0]||code===ids[1])
    pending.push({t:code===ids[0]?0:1,at:ring[(i-6)%8],w:[]});
  }
  old=p;
 }
}
if(String(counts)!=="54,73"||hits!==22||alt!==8||pending.length)throw Error("census");
if(first.v.at!==124716071||first.a.at!==34456327||String(first.v.w.slice(0,2))!=="6,9")throw Error("first two");
if(three.v.at!==531885701||three.a.at!==34456327||String(three.v.w)!=="6,9,6")throw Error("first three");
```

Only actual finite consecutive-prime patterns are asserted here. These observations do not imply an unbounded common continuation.
