# Shift 30: bounded-factor CRT cover for eleven and twelve protected marks

The [three exact ten-prime packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) leave a next search at shift 30. This note separates its full divisor-cover bottleneck from the [partial-wheel frontier through 73](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md) and from [optional-prime coexistence](https://github.com/eliottcassidy2000/abstract-structures/blob/1d7b16f2126911b22a17d2807a88c96c2cb9e947/abstract-concepts/gilbreath-optional-prime-conflict-hypergraph.md).

**Bound:** a full start-wheel cover needs cap at least 173 for eleven marks and at least 181 for twelve; cap 229 suffices for both. For twelve, the same cap-229 row simultaneously protects all twelve endpoints and covers the whole span. Neither is an actual prime packet yet.

## Physical problem and lower certificate

Read offsets in half units. Protect E=(0,30,62,99,137,167,215,245,275,305,335), optionally append 365. For odd start x a divisor p>2 covers a site i when x+2i=0 mod p. We may choose at most one residue i=r per p, and r must avoid all E residues. Conversely any such set of choices is realized by CRT, with sufficiently large starts making every covered site composite. For a lower bound it is harmless to require one legal class at every p: fill any missing selection with an arbitrary safe class.

Enumerate every legal choice through p=19 (2,880 for eleven marks, 2,016 for twelve). Keep the exact remaining set U. For each remaining prime p, let h(p) be the largest number of U sites selectable in one safe residue. The deficit `sum h(p)−|U|` must be nonnegative. Improve this by grouping **disjoint pairs** of primes: replace h(p)+h(q) by the exact maximum size of a union of two masks, one from each prime. This is still an upper bound on cover size; using overlapping pairs without correction would not be valid. A single pass greedily takes only pairs that strictly decrease the bound.

At cap 167, 31 eleven-mark roots first pass the separate-prime bound and none pass the paired bound. At 163 it is one and zero. At 173 the relaxed counts are 192 and six, so this particular certificate does not decide cap 173. For twelve marks the separate-prime and paired counts are (3,0) at cap 173, (47,0) at cap 179, and (243,20) at cap 181. Thus its lower cap is 181. The two bounds do not assume any relation between optimal starts.

## Upper certificates and an actual search calibration

Use the stride equal to the product of all primes through 229:
```
19078266889580195013601891820992757757219839668357012055907516904309700014933909014729740190
```
Certified residues for eleven and twelve, respectively:
```
3750465599832549909863113958415937299500252206655219174836532683777297231155145479170630443
15396460780949107042475664239544672768853645406865066084205871995531448391571144526792976889
```
The second residue also works for eleven. The first was constructed with an independent beam, so no nesting claim about it. Exact modular replay verifies endpoint compatibility and zero uncovered sites, irrespective of how the rows were found.

At cap 73 these exact-optimal rows give shorter starts:
```
stride 40729680599249024150621323470
eleven: 27070555743939980036213886193, 45 uncovered
twelve: 26501462189292810332689147723, 51 uncovered
```
For each of these two rows only, I scanned indices 0 through 1,999,999. Sieve endpoint marks up to 4093, then use seven-base strong probable-prime tests. No complete candidate survived on either row. Histograms indexed by the number of initial endpoint tests passed, after the entire small endpoint sieve: eleven [1547,260,67,14,3,1,1,0,0,0,0,0]; twelve [834,147,21,3,1,0,0,0,0,0,0,0,0]. This is a deterministic rejection of this finite scan (a genuine prime cannot fail a strong test), not a prime proof for partial candidates or an exhaustive search of the other optimal classes. The longest passing initial runs here are 6 and 4. The unresolved sites are not tested on a failed endpoint tuple.

## Replay

```js

const E=[0,30,62,99,137,167,215,245,275,305,335], S=new Set(E), W=335;
const P=Array.from({length:W-2},(_,i)=>i+3).filter(x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true});
const B=Array.from({length:W},(_,i)=>1n<<BigInt(i));
let all=0n;for(let i=1;i<W;i++)if(!S.has(i))all|=B[i];
const opt=p=>{let rows=[];for(let r=0;r<p;r++)if(!E.some(x=>x%p===r)){
let mask=0n;for(let i=r;i<W;i+=p)mask|=B[i];rows.push([r,mask&all]);}return rows;};
const O=Object.fromEntries(P.map(p=>[p,opt(p)]));
const bytes=Array.from({length:65536},(_,i)=>i.toString(2).replace(/0/g,"").length);
function pc(x){let a=0;while(x){a+=bytes[Number(x&65535n)];x>>=16n}return a;}
const mod=(a,p)=>(a%p+p)%p;
let states=[[all,[]]];
for(const p of P){if(p>19)break;states=states.flatMap(([m,rr])=>O[p].map(([r,o])=>[m&~o,[...rr,r]]));}


function pairbound(cap){
let survive=0,active=0,maxDebt=-Infinity,profile={},p3=[];
const ps=P.filter(p=>p>19&&p<=cap);
for(const [m,rr] of states){
const rows=ps.map(p=>{const ls=O[p].map(([r,o])=>[r,o&m,pc(o&m)]).filter(x=>x[2]).sort((a,b)=>b[2]-a[2]);return [p,ls[0]?.[2]??0,ls];});
const total=rows.reduce((a,b)=>a+b[1],0);let d=total-pc(m);
if(d<0)continue;
active++;
const used=new Set();
for(let i=0;i<rows.length&&d>=0;i++)if(!used.has(i))for(let j=i+1;j<rows.length&&d>=0;j++)if(!used.has(j)){
const [,A,U]=rows[i],[,B,V]=rows[j];if(!A||!B)continue;let b=0;
for(const [,x,X] of U){if(X+B<=b)break;for(const [,y,Y] of V){if(X+Y<=b)break;const z=X+Y-pc(x&y);if(z>b)b=z;}if(b===A+B)break;}
const loss=A+B-b;if(loss){used.add(i);used.add(j);d-=loss;break;}
}
if(d>=0){survive++;if(survive<=5)p3.push([d,rr]);}
}
return {cap,active,survive,p3};
}
const results=[163,167,173].map(c=>pairbound(c));
console.log(results);
if(results[1].active!==31||results[1].survive!==0)throw Error('lower bound');
function verify(e,a,step,cap,expected){
 a=BigInt(a);step=BigInt(step);const ps=P.filter(p=>p<=cap);
 if(step!==ps.reduce((m,p)=>m*BigInt(p),2n)||!(a&1n))throw Error('stride');
 const hit=i=>ps.some(p=>(a+BigInt(2*i))%BigInt(p)===0n);
 if(e.some(hit))throw Error('endpoint');
 const holes=Array.from({length:e.at(-1)},(_,i)=>i).filter(i=>!e.includes(i)&&!hit(i));
 if(holes.length!==expected)throw Error('holes');
 return holes;
}
{

const E=[0,30,62,99,137,167,215,245,275,305,335,365], S=new Set(E), W=365;
const P=Array.from({length:W-2},(_,i)=>i+3).filter(x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true});
const B=Array.from({length:W},(_,i)=>1n<<BigInt(i));
let all=0n;for(let i=1;i<W;i++)if(!S.has(i))all|=B[i];
const opt=p=>{let rows=[];for(let r=0;r<p;r++)if(!E.some(x=>x%p===r)){
let mask=0n;for(let i=r;i<W;i+=p)mask|=B[i];rows.push([r,mask&all]);}return rows;};
const O=Object.fromEntries(P.map(p=>[p,opt(p)]));
const bytes=Array.from({length:65536},(_,i)=>i.toString(2).replace(/0/g,"").length);
function pc(x){let a=0;while(x){a+=bytes[Number(x&65535n)];x>>=16n}return a;}
const mod=(a,p)=>(a%p+p)%p;
let states=[[all,[]]];
for(const p of P){if(p>19)break;states=states.flatMap(([m,rr])=>O[p].map(([r,o])=>[m&~o,[...rr,r]]));}


function pairbound(cap){
let survive=0,active=0,maxDebt=-Infinity,profile={},p3=[];
const ps=P.filter(p=>p>19&&p<=cap);
for(const [m,rr] of states){
const rows=ps.map(p=>{const ls=O[p].map(([r,o])=>[r,o&m,pc(o&m)]).filter(x=>x[2]).sort((a,b)=>b[2]-a[2]);return [p,ls[0]?.[2]??0,ls];});
const total=rows.reduce((a,b)=>a+b[1],0);let d=total-pc(m);
if(d<0)continue;
active++;
const used=new Set();
for(let i=0;i<rows.length&&d>=0;i++)if(!used.has(i))for(let j=i+1;j<rows.length&&d>=0;j++)if(!used.has(j)){
const [,A,U]=rows[i],[,B,V]=rows[j];if(!A||!B)continue;let b=0;
for(const [,x,X] of U){if(X+B<=b)break;for(const [,y,Y] of V){if(X+Y<=b)break;const z=X+Y-pc(x&y);if(z>b)b=z;}if(b===A+B)break;}
const loss=A+B-b;if(loss){used.add(i);used.add(j);d-=loss;break;}
}
if(d>=0){survive++;if(survive<=5)p3.push([d,rr]);}
}
return {cap,active,survive,p3};
}
const r=[173,179,181].map(c=>pairbound(c));
console.log(r);
if(r[1].active!==47 || r[1].survive!==0)throw Error('twelve-mark lower bound');
}
const E12=[...E,365];
verify(E,'3750465599832549909863113958415937299500252206655219174836532683777297231155145479170630443','19078266889580195013601891820992757757219839668357012055907516904309700014933909014729740190',229,0);
verify(E12,'15396460780949107042475664239544672768853645406865066084205871995531448391571144526792976889','19078266889580195013601891820992757757219839668357012055907516904309700014933909014729740190',229,0);
verify(E,'27070555743939980036213886193','40729680599249024150621323470',73,45);
verify(E12,'26501462189292810332689147723','40729680599249024150621323470',73,51);

function screen(M,A,E,N){
const Q=[];for(let p=79;p<=4093;p++){let ok=true;for(let j=2;j*j<=p;j++)if(p%j===0){ok=false;break}if(ok)Q.push(p);}
const flag=new Uint8Array(N);
for(const p of Q){const bn=BigInt(p), a=Number(A%bn), step=Number(M%bn);let inv=1;while(inv*step%p!==1)inv++;
const rs=new Set(E.map(e=>((p-(a+2*e)%p)*inv)%p));for(const r of rs)for(let j=r;j<N;j+=p)flag[j]=1;
}
function sp(n){let a=n-1n,k=0;while((a&1n)===0n){a>>=1n;k++}
for(const b of [2n,3n,5n,7n,11n,13n,17n]){
let r=1n,c=b;for(let t=a;t;t>>=1n){if(t&1n)r=r*c%n;c=c*c%n;}
if(r===1n||r===n-1n)continue;let ok=false;for(let j=1;j<k;j++){r=r*r%n;if(r===n-1n){ok=true;break;}}if(!ok)return false;}
return true;}
let h=Array(E.length+1).fill(0), best=-1,wr=null;for(let i=0;i<N;i++)if(!flag[i]){
const x=A+M*BigInt(i);let j=0;while(j<E.length&&sp(x+BigInt(2*E[j])))j++;h[j]++;if(j>best){best=j;wr=[i,String(x)];}}
return {N,h,best,wr};}

console.log(screen(40729680599249024150621323470n,27070555743939980036213886193n,E,2000000));
console.log(screen(40729680599249024150621323470n,26501462189292810332689147723n,E12,2000000));
```
