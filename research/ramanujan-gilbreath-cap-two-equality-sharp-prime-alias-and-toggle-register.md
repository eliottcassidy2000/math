# At equality, the first cap that loses the address is already two

This sharpens the [actual-prime cap-three boundary example](https://github.com/eliottcassidy2000/math/blob/42c07f39b6c412c7ceb319af6f3c5e671cc52550/research/gilbreath-two-register-exit-not-autonomous-actual-primes.md). For an old right edge r_j, the appended half-gap t produces y_0=t and y_(j+1)=|y_j−r_j|. The outgoing address is the last depth attaining the maximum of y. Set the old maximum and appended half-gap both equal to 2.

Consecutive-prime packets of five old gaps, followed in each case by the *actual* next half-gap 2, are:
```
914321, 914327, 914339, 914351, 914357, 914359; next 914363
1994441, 1994459, 1994467, 1994471, 1994477, 1994479; next 1994483
old edges: (1,2,1,2,2) and (1,2,1,0,2)
new edges: (2,1,1,0,2,0) and (2,1,1,0,0,2)
```
Their incoming ordered parity and **every** incoming last-height crossing agree. In both cases the last depths reaching at least 1 or 2 are 4, and greater thresholds never occur. The new last maximum lies at depth **4 versus 5**. Cap 1 cannot give this obstruction because the incoming parity tape already gives the entire binary edge.

There is also a seven-old-gap example with matching first and last old half-gaps (12,1), span 66, incoming parity and all last crossings, and a literal common next half-gap of 2:
```
starts 15810607 and 31816867
old words: (12,8,1,6,3,2,1) and (12,6,3,6,3,2,1)
old edges: (1,1,0,2,2,2,1) and (1,1,0,2,0,2,1)
new last maxima: depths 6 and 5
```
This pair shares the last two gaps, but not the first two; no such stronger prefix claim is made. These local examples do not alter any of the checked 21 receipts or start at prime 2.

## Exact repair: the last effective toggle and one bit

The parity of y_j is the prefix XOR of the incoming r's. It gives the boundaries of every run of even y. When y is odd it must equal 1. Entering an even run from an odd one sends 1 to 0, since the switching r equals 1. In the interior of an even run, r=0 leaves y unchanged and r=2 toggles between 0 and 2. An incoming 2 at an *odd* y is inert. This separates the **last incoming 2** kept by a crossing record from the **last effective 2**.

On actual prime windows in this cap-two case, r_0=1: if the last old and newly appended half-gaps were both 2 then the three consecutive primes would be spaced 4,4. One is divisible by 3; the only positive starting possibility containing 3 is (3,7,11), which is not consecutive. Thus the initial even run ends at depth zero.

Given the parity tape, mark J, the last index j with r_j=2 and y_j even, or mark that there is none. If there is none, no later y attains 2. Otherwise mark the parity of the number of such toggles in the even run containing J. If it is odd, the last new maximum is at the end of that run (known from parity); if it is even, the last new maximum is at depth J, just before the final toggle returns it to zero. Every later even run has no toggle and enters at zero. This is a sufficient address-and-bit decoder for the outgoing register, not a claim that the marks are maintained automatically on the next append. Compare the [binary suffix count/first/last register](https://github.com/eliottcassidy2000/math/blob/f8ff226b143487dac856052f87032cb787acba/research/gilbreath-binary-suffix-three-register-cap-and-hot-switch-range.md): here two, not one, is the marked magnitude and it acts only in an even carry run.

The distinction between two *summary* fields and many named reads is sharp in a simple family. For L free places, use old right edges (1,1,0^L,1,2) and the L edits changing exactly one of those L zeros to 2. They have the same parity and all incoming last crossings. Append 2. The baseline's last maximum is at depth 0 and all edited histories have it at depth L+2. Even to distinguish these two addresses by exact individual old-height queries requires L queries in the worst case, including with adaptive selection: along the baseline transcript an unqueried site can hold the single toggle. All these right edges are realized by positive top words, by the [right-edge Pascal inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/4e6d37d0352e6f3b5271907b8ba8c0cad80bdf1d/abstract-concepts/gilbreath-exit-apex-predictive-state-lower-bound.md); a common scale passes every prime wheel for this fixed length, with the cap and append scaled together. This family is not shown to occur on actual primes. The archive's [full actual-prime last-crossing obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/aea89cb1af7fbff0252a39c486b17ae0dc488bca/abstract-concepts/gilbreath-actual-prime-full-last-crossing-regeneration-collision.md) and [firm 21-receipt check](https://github.com/eliottcassidy2000/math/blob/5a1dd82248641590d03cfe46eac4f2a4b3884c95/research/hardy-gilbreath-two-register-handoff-21-prime-receipts.md) are different claims.

## Minimal width for the basic cap-two prime obstruction

Five old gaps is sharp for identical ordered parity and all last crossings. For the finite lower check, r_0=1 as above. Every candidate suffix is extended one gap to the left. A prepend x gives a new apex by folding x through the old **left** edge; to retain right cap at most 2 its new apex must be 0, 1, or 2. Invert each gate by preimages a+x and a−x when nonnegative, then require the final raw prepend to be positive. This exhausts all positive words of these widths without imposing a guessed bound on their gaps. For width at most four, discard the prime tuples excluded by their small wheels (except for actual packets beginning at 3, 5, 7, checked directly). The surviving cap-two counts by widths 1–4 are 0,1,3,15, and there is no alias. The five-gap prime pair above attains the lower bound. Beyond that, the analogous check also excludes a cap-two alias with equal endpoints and span through width five, but does not assert that seven is sharp with the extra marks.

```js
const P=[[914321,914327,914339,914351,914357,914359,914363],[1994441,1994459,1994467,1994471,1994477,1994479,1994483],[15810607,15810631,15810647,15810649,15810661,15810667,15810671,15810673,15810677],[31816867,31816891,31816903,31816909,31816921,31816927,31816931,31816933,31816937]];
const isp=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const diff=g=>g.slice(1).map((x,i)=>Math.abs(x-g[i]));
const edge=g=>{let e=[];while(g.length){e.push(g.at(-1));g=diff(g);}return e;};
const actual=P.map(p=>{
 const q=[];for(let j=p[0];j<=p.at(-1);j++)if(isp(j))q.push(j);
 if(q.join()!==p.join())throw Error('not consecutive primes');
 const g=p.slice(1).map((x,i)=>(x-p[i])/2);
 const r=edge(g.slice(0,-1)),y=edge(g);
 if(g.at(-1)!==2||Math.max(...r)!==2||Math.max(...y)!==2)throw Error('caps');
 return {g,r,y,signature:r.map(v=>v&1).join('')+':'+r.findLastIndex(v=>v>=1)+':'+r.lastIndexOf(2)};
});
if(actual[0].signature!==actual[1].signature||actual[2].signature!==actual[3].signature||
   actual.map(o=>o.y.lastIndexOf(2)).join()!=='4,5,6,5')throw Error('alias');
function mincheck(nmax){
 const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));const E=(a,side)=>{let b=[];while(a.length){b.push(side?a.at(-1):a[0]);a=D(a);}return b;};
 const adm=g=>{let s=0,p=[0]; for(const a of g.concat([2]))p.push(s+=2*a);
 return [3,5,7].every(k=>p.length<k||new Set(p.map(x=>x%k)).size<k);};
 const F=Array.from({length:nmax+1},()=>[new Map(),new Map(),new Map()]), ct=Array(nmax+1).fill(0),coll=F.map(()=>[]);
 function tally(g,force=false){let n=g.length;if(!force&&!adm(g))return;ct[n]++;const r=E(g,1);const y=[2];r.forEach(v=>y.push(Math.abs(y.at(-1)-v)));
 const key=r.map(x=>x&1).join("")+":"+r.findLastIndex(x=>x>=1)+":"+r.lastIndexOf(2);const keys=[key,key+":"+g[0]+":"+g.reduce((a,b)=>a+b,0),key+":"+g[0]+":"+g[1]+":"+g.at(-2)+":"+g.reduce((a,b)=>a+b,0)];
 keys.forEach((k,j)=>{if(coll[n][j])return; const b=F[n][j].get(k),a={g,r,y};if(!b)F[n][j].set(k,a); else if(b.y.lastIndexOf(2)!==y.lastIndexOf(2))coll[n][j]=[b,a];});
 }
 function dfs(g){const n=g.length;if(n>nmax)return;if(E(g,1).includes(2))tally(g);
 if(n===nmax)return;const b=E(g,0);let S=new Set([0,1,2]);for(let i=b.length-1;i>=0;i--){let T=new Set();for(const x of S){T.add(b[i]+x);if(b[i]>=x)T.add(b[i]-x);}S=T;}
 for(const x of S)if(x>0)dfs([x,...g]);
 }
 dfs([1]);
 const P=[];for(let p=3;p<=71;p++){let ok=true;for(let q=2;q*q<=p;q++)if(p%q===0){ok=false;break;}if(ok)P.push(p);}
 for(const start of [3,5,7]){const i=P.indexOf(start);for(let n=1;n<=nmax;n++){const g=P.slice(i,i+n+1).slice(1).map((p,k)=>(p-P[i+k])/2);if(g.length===n&&g.at(-1)===1&&P[i+n+1]-P[i+n]===4&&Math.max(...E(g,1))===2&&!adm(g))tally(g,true);}}
 return {ct,coll};
}
const proof=mincheck(5);
if(proof.ct.slice(1,5).join()!=='0,1,3,15'||proof.coll.slice(0,5).some(a=>a[0])||
   proof.coll.slice(0,6).some(a=>a[1]))throw Error('minimal width');
```

AI-assisted proof and exact replay.
