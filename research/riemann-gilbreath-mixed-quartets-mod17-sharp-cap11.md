# The mixed 18+21 pair: 17 forces cap 11; 19 does not

Keep the [wheel-13 mixed pair](https://github.com/eliottcassidy2000/math/blob/6f761563b286267db1c84cff12e6d36bc3db14bc/research/euclid-gilbreath-wheel13-mixed-quartets-sharp-cap7.md), with the same marked states at starts 277 and 340, physical endpoints 0 and 625, and unchanged form of the four alternatives. Vary the root residue modulo the new prime, keeping its old wheel phase fixed.

Adding 17 leaves five phases (3,6,10,15,16) if one only reads the union of quartet positions and the frame endpoints. In phases 3,10,15 there is no admissible first marked history of cap at most 11; in phase 6 there is no second history of that cap. Phase 16 supports both. It requires the last bridge to cross the allowed-offset gap 361→372, so the cap is at least 11. At cap 11 take histories `5424` and `5643`; the three bridges have largest gaps 9, 5, 11, and can each be formed by visiting all their allowed offsets. Thus 11 is exact. Without the quartet marks the same enlarged wheel still connects the 625 frame at cap 7 for other phases.

Instead add 19 (but not 17). The pair still glues at cap 7 in phase 3, with the same two histories; the bridge maxima are 7, 5, 7. The older wheel-13 cut already rules out cap 6.

## Replay

```js
const P=[3,5,7,11,13], C=["335","353","515","533"];
const marks=[["4,2,0,1"],["3,1,0,1","3,1,1,1","3,1,1,0"]];
function put(E,x){let F=[x];for(const y of E)F.push(x=Math.abs(x-y));return F;}
function test(q,r,cap){
 const ok=s=>s>=0&&P.every(p=>(527+2*s)%p)&&(r+2*s)%q;
 if(!ok(0)||!ok(625)||![[277,"34"],[340,"424"]].every(([s,u])=>
   C.every(w=>{let j=s;return ok(j)&&[...w+u].every(x=>ok(j+=+x));})))return 0;
 function bridge(a,b){
  if(!ok(a)||!ok(b)||a>b)return false;
  let last=a;for(let s=a+1;s<=b;s++)if(ok(s)){if(s-last>cap)return false;last=s;}
  return true;
 }
 function hist(s,mark,u){
  for(let a=1;a<=cap;a++)for(let b=1;b<=cap;b++)
   for(let c=1;c<=cap;c++)for(let d=1;d<=cap;d++){
    const t=s-a-b-c-d;
    if([t,t+a,t+a+b,s-d,s].every(ok)&&
      mark.includes([a,b,c,d].reduce(put,[]).join())&&bridge(u,t))return true;
   }
  return false;
 }
 return bridge(361,625)&&hist(277,marks[0],0)&&hist(340,marks[1],295)?2:1;
}
const phases=(q,cap,score)=>Array.from({length:q},(_,i)=>i).filter(r=>test(q,r,cap)>=score);
if(phases(17,11,1).join()!=="3,6,10,15,16"||phases(17,10,2).length||
   phases(17,11,2).join()!=="16"||phases(19,7,2).join()!=="3")throw Error("phase cap");
```

The bridge test forgets the incoming difference state only where the next four prescribed gaps overwrite it. This is an exact separation of raw local feasibility, the finite marked history, and the global carrier cap. Neither added prime certifies the retained sites as actual primes.
