# Exactly sixteen fixed named divisibility tests for the eight-gap simplex

Use [Hadamard's endpoint-span certificate](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md). A test is a pair (j,q): reject the hypothetical j-th new endpoint if divisible by q∈{3,5,7}, except when the endpoint is q itself. Use the **same** chosen endpoint-slot tests at every prefix, unlike the [per-prefix sparse guards](https://github.com/eliottcassidy2000/math/blob/17b33a9e1a20a319b52a3ee0e95b1af6252be96d/research/riemann-gilbreath-eight-gap-sparse-wheel-guards.md).

Exactly **16 tests** are necessary and sufficient, and there are only two minimum banks:
- Test 3 and 5 at each of slots 1 through 7 (14 tests).
- Test 7 at slot 7.
- Test 7 at **either** slot 1 **or** slot 6.

Neither bank checks the eighth slot. This is true for both conventions: total future span at most the observed eight-gap span, or exactly the observed span. The exact-span version already forces every mandatory test for the more permissive at-most-span version.

## Complete finite certificate

At prefixes beginning from 211 the published simplex theorem needs no wheel tests. For the earlier 45 prefixes, enumerate increasing endpoint tuples inside the supplied span, apply the actual old-edge update, and retain the unsafe tuples. Record for each such tuple the set of named divisibility tests rejecting it. A fixed bank is valid exactly when it hits every recorded set. It suffices to retain the inclusion-minimal sets.

```
                                 at most span      exact span
tuples                             10,791,826       3,759,961
unsafe tuples                          24,702          14,892
distinct unsafe test sets               9,086           5,325
inclusion-minimal test sets                 16              16
```
Both reduced constraint families consist of the same 15 singletons and the same doubleton {(1,7),(6,7)}. This proves both the lower bound and completeness of the two banks. In particular "knowing the actual final endpoint" does not remove any singleton obstruction.

## Independent replay

```js
const z=new Uint8Array(2000),P=[];
for(let i=2;i*i<z.length;i++)if(!z[i])for(let j=i*i;j<z.length;j+=i)z[j]=1;
for(let i=3;i<z.length;i+=2)if(!z[i])P.push(i);
const masks=[new Set(),new Set()],count=[0,0],bad=[0,0];let E=[];
for(let n=0;n<=44;n++){
 if(n){let x=(P[n]-P[n-1])/2,v=[x];for(const y of E){x=Math.abs(x-y);v.push(x);}E=v;}
 const p=P[n],S=(P[n+8]-p)/2;
 const guard=Array.from({length:S+1},(_,i)=>[3,5,7].reduce((x,q,j)=>x|(+((p+2*i)!==q&&(p+2*i)%q===0)<<j),0));
 const lanes=Array.from({length:9},(_,i)=>new Uint8Array(E.length+i));lanes[0].set(E);
 function visit(k,at,failed,mask){
  if(k===8){count[0]++;if(at===S)count[1]++;if(failed){
   bad[0]++;masks[0].add(mask);if(at===S){bad[1]++;masks[1].add(mask);}
  }return;}
  for(let x=at+1;x<=S-(7-k);x++){
   let v=x-at;lanes[k+1][0]=v;
   for(let i=0;i<lanes[k].length;i++){v=Math.abs(v-lanes[k][i]);lanes[k+1][i+1]=v;}
   visit(k+1,x,failed||v>1,mask|(guard[x]<<(3*k)));
  }
 }
 visit(0,0,false,0);
}
if(String(count)!=='10791826,3759961'||String(bad)!=='24702,14892'||String(masks.map(m=>m.size))!=='9086,5325')throw Error("census");
function pop(x){let s=0;for(;x;x&=x-1)s++;return s;}
const wanted=[1,2,8,16,64,128,512,1024,4096,8192,32768,65536,131076,262144,524288,1048576];
for(const m of masks){
 const h=[];for(const x of [...m].sort((a,b)=>pop(a)-pop(b)))if(!h.some(y=>(x&y)===y))h.push(x);
 if(String(h.sort((a,b)=>a-b))!==String(wanted))throw Error("hitting constraints");
}
```
This is a uniform bank on the supplied finite prime-prefix panel and fixed prime set {3,5,7}, not a statement about all prime prefixes or arbitrary divisibility tests.
