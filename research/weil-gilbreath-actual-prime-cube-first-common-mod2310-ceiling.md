# The first complete common-2310 wheel phase is 529

For the actual-prime three-switch template with paired gaps (12,18) or (18,12) and a final gap of 12, the smallest ceiling on the eight starting primes **above 11**, when all share a phase mod 2310, is **112,292,574,769**. Its phase is **529**. This is a finite search statement about this template, not a claim about other palettes or the prime-2 wall. It improves the [first published mod-2310 certificate](https://github.com/eliottcassidy2000/math/blob/44a61d9e94da597e25228fb4c93b162b650d1157/research/littlewood-gilbreath-actual-prime-three-switch-cube-common-mod2310.md), which used phase 221 and did not claim a minimum ceiling.

Smallest starts in phase 529, in mask order: `4122477349, 112292574769, 22644496249, 40547788579, 9168452899, 11907431449, 32300134549, 70160725009`. Independent trial division of all 824 positions certifies exact consecutiveness. The apex is 0 for even mask parity and 6 for odd parity; the common phase plus any two named gaps still has identical observations on the two uniform banks. The linked [shallow-cell read theorem](https://github.com/eliottcassidy2000/math/blob/9d4e3bd91540ff8e1207be0fc6e74bbf89be052a/research/weil-gilbreath-actual-prime-cube-shallow-apex-fault-budgets.md) therefore applies to this smaller certificate as well.

At or below the ceiling, the masks present in the four eligible phases are:

- 221: 0, 1, 2, 3, 4, 5, 6
- 529: 0, 1, 2, 3, 4, 5, 6, 7
- 991: 0, 2, 3, 4, 6, 7
- 2069: 0, 1, 2, 4, 5, 6, 7

The four phases follow by enumerating r modulo 2310 against the union of eleven possible prime offsets; each (r+v) must be a unit for all eleven offsets. Phase 529 is the only complete phase by the ceiling, and its last mask is 1.

## Exhaustion

For each phase write (x=r+2310i). Mark the five fixed sites (0,30,60,90,102) by ordinary Eratosthenes in the index (i); a prime (p>11) strikes the residue (-(r+v)/2310\bmod p). Start a strike only at a multiple at least (p^2). On a survivor test both options in each pair and then every other interior even offset. The wheel ensures the prescribed sites are already coprime to the primes through 11; odd offsets from the odd start cannot be prime. Below the stated sizes the Number operations in the replay are exact where they operate on integers; the quotients used for ceiling computations are safely resolved (denominators at most (2310\sqrt{112292574872})). The result comes from this exact segmented sieve, not a heuristic density estimate.

```js
const scan=(lo,hi,early=true)=>{
 const core=[0,30,60,90,102], offs=[0,12,18,30,42,48,60,72,78,90,102], phases=[221,529,991,2069], step=2310;
 const lim=Math.floor(Math.sqrt(hi+102)),small=new Uint8Array(lim+1),ps=[];
 function inverse(a,b){let p=b,s=1,t=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[s,t]=[t,s-q*t]}return (s%p+p)%p;}
 for(let p=3;p<=lim;p+=2)if(!small[p]){
 if(p>11)ps.push([p,inverse(step%p,p)]);
 for(let u=p*p;u<=lim;u+=2*p)small[u]=1;
 }
 const hits=Object.fromEntries(phases.map(r=>[r,{}]));
 function prime(x){
 if(x<2)return false;
 for(const p of [2,3,5,7,11])if(x%p===0)return x===p;
 for(const [p] of ps){if(p*p>x)break;if(x%p===0)return false}
 return true;}
 const width=1<<20;
 for(let a=Math.floor(lo/step);a*step<hi;a+=width){
 for(const r of phases){
 const h=hits[r];if(Object.keys(h).length===8)continue;
 const x0=a*step+r,n=Math.min(width,Math.ceil((hi-x0)/step));if(n<=0) continue;
 const dead=new Uint8Array(n);
 for(const [p,inv] of ps){
 if(p*p>x0+step*(n-1)+102)break;
 for(const v of core){
 let i=((p-((x0+v)%p))*inv)%p;
 if(x0+v+i*step<p*p)i+=p*Math.ceil((p*p-x0-v-i*step)/(p*step));
 for(;i<n;i+=p)dead[i]=1;
 }}
 for(let i=0;i<n;i++){
 if(dead[i])continue;const x=x0+i*step;
 if(x<Math.max(13,lo))continue;
 let w=0,good=true;
 for(let j=0;j<3;j++){
 const u=prime(x+30*j+12),v=prime(x+30*j+18);
 if(u===v){good=false;break}if(v)w|=1<<j;
 }
 if(!good||h[w])continue;
 for(let j=2;j<102;j+=2)if(!offs.includes(j)&&prime(x+j)){good=false;break}
 if(good)h[w]=x;
 }
 }
 if(early&&phases.some(r=>Object.keys(hits[r]).length===8))break;
 }
 return hits;
};
const hi=112292574769, out=scan(0,hi+1,false);
const expected={"221":[0,1,2,3,4,5,6],"529":[0,1,2,3,4,5,6,7],"991":[0,2,3,4,6,7],"2069":[0,1,2,4,5,6,7]};
for(const [r,h] of Object.entries(expected)){
 const got=Object.keys(out[r]).map(Number);
 if(String(got)!==String(h))throw Error([r,got,h]);
}
const starts=[4122477349,112292574769,22644496249,40547788579,9168452899,11907431449,32300134549,70160725009];
function trial(n){
 if(n<2)return false;
 for(let p=2;p*p<=n;p+=(p===2?1:2))if(n%p===0)return false;
 return true;
}
for(let w=0;w<8;w++){
 const n=starts[w],want=[0];
 for(let j=0;j<3;j++)want.push(30*j+((w>>j&1)?18:12),30*(j+1));
 want.push(102);
 const got=Array.from({length:103},(_,i)=>i).filter(i=>trial(n+i));
 if(n%2310!==529||out[529][w]!==n||String(got)!==String(want))throw Error(w);
}
```

The historical [cap-ten wheel](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/gilbreath-cap-ten-prime-wheel-210-2310-sharp-second-drop.md) controls a different prime language: unit eligibility alone does not certify this 12/18 template. The [local-zero wheel compiler](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/05-knowledge/results/endpoint_coverage_compiler_20261111/wheel.py) supplies the screen-versus-prime distinction; testing all interior sites gives the additional consecutive-prime mark. The [marked reset phase law](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/hardy-gilbreath-full-range-reset-prime-wheel.md) computes CRT eligibility by forbidden offsets, the same role played here by the union of switch sites. A full common phase mod 30030 is not asserted.
