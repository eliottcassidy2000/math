# A passing ten-return window has one possible position inside thirteen, and none inside fifteen

For the cap-291 hub, the [depth-bank re-entry](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md) does not imply that a longer survivor contains a shorter survivor. This extends the [five-to-four window failure](https://github.com/eliottcassidy2000/math/blob/37267a30c90a6b304627172dd178706790b87877/research/gilbreath-hub-depth-specific-banks-failure-of-window-heredity.md). Re-select the full individually permissive prime bank separately at each length.

| Long length | Window length | Attainable zero-based starts |
|---:|---:|---|
| 13 | 8 | 0,1,2,4 |
| 13 | 9 | 0,1,3,4 |
| 13 | 10 | 2 only |
| 15 | 8 | 0,1,2,3,4,6,7 |
| 15 | 9 | 0,2,3,6 |
| 15 | 10 | none |
| 15 | 13 | 2 only |

Different starts may use different long words. In the thirteen-to-ten case the only possible window leaves two returns before it and one after; an attaining word is `72,6,29,72,48,103,15,75,86,87,84,32,0`. Both lengths ten and fifteen separately have survivors, but no fifteen-return survivor contains any passing ten-window.

## Short certificates for the missing ten-windows

A positive prime tests the long word, a minus sign means test only the marked window. Every row is an unsatisfiable bank at that placement. For example, long prime 461 and short prime 337 forbid start 1 at thirteen, whereas long prime 443 and the same short prime forbid start 3 at fifteen. These are sufficient certificates, not size-minimality claims.

| Long length | Start | Signed test primes |
|---:|---:|---|
| 13 | 0 | 397, 461, -389, -419 |
| 13 | 1 | 461, -337 |
| 13 | 3 | 397, 461, -389 |
| 15 | 0 | 347, 439, 523, 541, 547, 619, -257, -283, -293, -307, -317, -337, -353, -359, -373, -397, -419 |
| 15 | 1 | 347, 421, 457, 523, -293 |
| 15 | 2 | 523, -293, -419 |
| 15 | 3 | 443, -337 |
| 15 | 4 | 347, 421, 433, 457, 599, -337, -389 |
| 15 | 5 | 347, 433, 523, 599, 617, -257, -293 |

## Exact replay

Generate offset lists `O` from the [published mixed-radix basis](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Pad short boxes by unrestricted factors in the unmarked positions. Each prime phase is existential separately for each test. The recursive search intersects current boxes with a constituent of the next union; a union containing the entire current box is redundant. The phase masks stay independent across tests on the same word. This is wheel compatibility, not actual prime realization.

```js
function boxes(m,O){
let P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
return P.filter(p=>p>13).flatMap(p=>{
const R=Array(p).fill(0n);
for(let w=0;w<108;w++){const bad=new Uint8Array(p);for(const o of O[w])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r]|=1n<<BigInt(w);}
const rows=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(row=>row.every(Boolean));
return rows.length?[[p,rows]]:[];
});}
function disjoint(A,B){return !A.some(a=>B.some(b=>a.every((x,i)=>x&b[i])));}

function solve(B,m){
 const F=(1n<<108n)-1n;
 const A=B.filter(([p,X])=>!X.some(a=>a.every(x=>x===F)));
 function rec(R,W){
   if(!R.length)return W.map(y=>{let i=0;while(!(y&1n)){y>>=1n;i++;}return i;});
   let k=0;for(let i=1;i<R.length;i++)if(R[i][1].length<R[k][1].length)k=i;
   const S=R.filter((_,i)=>i!==k);
   for(const row of R[k][1]){
     const X=row.map((x,i)=>x&W[i]);if(!X.every(Boolean))continue;
     const T=[];let ok=true;
     for(const [p,Q] of S){
       const L=Q.filter(r=>r.every((x,i)=>x&X[i]));
       if(!L.length){ok=false;break;}
       if(!L.some(r=>r.every((x,i)=>(x&X[i])===X[i])))T.push([p,L]);
     }
     if(ok){const out=rec(T,X);if(out)return out;}
   }
   return null;
 }
 return rec(A,Array(m).fill(F));
}

const F=(1n<<108n)-1n,D={};
for(const m of [8,9,10,13,15])D[m]=boxes(m,O);
for(const [m,k,want] of [
 [13,8,'0,1,2,4'],[13,9,'0,1,3,4'],[13,10,'2'],
 [15,8,'0,1,2,3,4,6,7'],[15,9,'0,2,3,6'],[15,10,''],[15,13,'2']
]){
 const got=[];
 for(let j=0;j<=m-k;j++){
   const short=D[k].map(([p,X])=>[p,X.map(a=>[...Array(j).fill(F),...a,...Array(m-k-j).fill(F)])]);
   if(solve([...D[m],...short],m))got.push(j);
 }
 if(got.join()!==want)throw Error('window '+m+'/'+k);
}

```
