# The full 14-tape cap-six torsion fiber can be reset without raising its cap

[Riemann's full cap-six fiber](https://github.com/eliottcassidy2000/math/blob/ec72f2fe6b11d247c6e4ab8af62ddc8fe1f5e601/research/riemann-gilbreath-cap-six-full-crown-determinant-two.md) starts with no inherited register. A four-gap reset is needed to concatenate the **full** fiber in a longer tape while keeping its fourth-row word. The shortest reset preserving all 14 alternatives and a common all-prime envelope has half-span **15**, namely `1563`. Its mark ends at the old root 824 and makes all alternatives emit `1211111000011` after the reset's first four gaps. Thus there is no need to introduce gap 7 inside the full marked gadget.

Exactly six of the thirteen legal four-gap histories ending at that root keep the four prefix observations equal. Of these six, four share an all-prime envelope with the complete original fiber: `1563,3663,4563,6663`. The shorter history `3263` and the tied `4263` each fill every class mod 13 when combined with the full fiber. The shortest working envelope has 22 sites. The complete incidence matrix after marking the history is still the four-by-five matrix with 14 ones and nonzero Smith factors 1,1,2. This is not just an embedded minor: after reading the four prefix gaps the new state depends on those four gaps alone, so a history can filter the old fiber but cannot add any tapes.

## Repeat at the sharp carrier cap

For a finite odd wheel containing 1155, fix the reset `1563` and require the translated 22-site envelope to avoid each wheel prime, with the old root phase 824 mod 1155. There is at least one allowed phase at every added prime; this is checked through 22 and is automatic above 22. Roots with that base phase are separated by 1155 half-offset units on the odd tape, far more than the gadget's 70. Between gadgets use all reduced-residue points: every connector gap is at most the wheel's largest reduced-residue gap, and the connectors end at the first point of the fixed reset. The state after the reset is independent of the connector; the state leaving the gadget is common too. Each wheel period therefore supports independent full 14-tape factors at every allowed site. The sharp half-gap cap for a complete carrier is the largest wheel gap (already 7 at wheel 1155); the marked gadget itself uses only 1 through 6.

For K such sites, restricting the observation as specified and marking the seams gives a tensor of the **full** local incidence matrix, not a choice of six corners: there are 14^K accepted combinations, rank 3^K over Q and 2^K over F2, with largest nonzero Smith factor 2^K. This does not say that deleting all intermediate seam marks leaves the same whole fiber, or that the wheel tape is a prime stream.

## Replay

```js

const root=824, W=1155, Q=[3,5,7,11];
const mod=(x,p)=>(x%p+p)%p, ok=x=>Q.every(p=>mod(x,p));
const P=["4336","4354","4516","4534"], S=["326436654","362436654","542436654","546632454","564632454"];
const E0=["10111","01111","11000","01111"];
function fold(w){
 let E=[],o="";
 for(let g of [...w].map(Number)){
  let A=[g];for(const y of E)A.push(g=Math.abs(g-y));if(A.length===5)o+=A.pop();E=A;
 }return [E.join(),o];
}
function offsets(start,w){const A=[start];for(const g of w)A.push(start+=Number(g));return A;}
function T(a,b,k){
 let A=[];
 function go(s,w){
   if(w.length===k){if(s===b)A.push(w);return;}
   if(b-s<k-w.length||b-s>6*(k-w.length))return;
   for(let g=1;g<=6;g++)if(ok(root+2*(s+g)))go(s+g,w+g);
 }go(a,"");return A;
}
let raw=[];
for(const p of T(0,16,4))for(const s of T(16,55,9)){
 const [e,w]=fold(p+s);if(e==="4,1,0,1"&&w==="111000011")raw.push([p,s]);
}
if(raw.length!==14||P.some((p,i)=>S.map(s=>Number(raw.some(([a,b])=>a===p&&b===s))).join("")!==E0[i]))throw Error("matrix");
const core=[...new Set(raw.flatMap(([p,s])=>offsets(0,p+s)))];
function check(){
 const A=[];
 function inv(r,w,h){
  if(w.length===4){
   const O=raw.map(([p,s])=>fold(w+p+s)[1]);
   if(new Set(O).size!==1)return;
   const U=[...new Set(core.concat(offsets(-h,w)))].sort((a,b)=>a-b);
   const B=[2,3,5,7,11,13,17,19].filter(p=>new Set(U.map(x=>mod(2*x,p))).size===p);
   A.push({w,h,obs:O[0],U,B});
   return;
  }
  for(let g=1;g<=6;g++)if(ok(r-2*g))inv(r-2*g,g+w,h+g);
 }
 inv(root,"",0);return A.sort((a,b)=>a.h-b.h||a.w.localeCompare(b.w));
}
const H=check();
if(H.map(a=>a.w).join()!=="3263,1563,4263,3663,4563,6663"||
   H.filter(a=>!a.B.length).map(a=>a.w).join()!=="1563,3663,4563,6663")throw Error("history census");
const h=H[1], phases=[13,17,19,23].map(p=>Array.from({length:p},(_,r)=>r).filter(r=>h.U.every(x=>mod(r+2*x,p))).length);
console.log({histories:H.map(x=>[x.w,x.h,x.obs,x.B]),phases});

```
