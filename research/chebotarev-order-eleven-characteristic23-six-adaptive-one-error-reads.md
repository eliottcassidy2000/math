# One adaptive read removes the characteristic-23 penalty

Over F₂₃, the [fixed order-eleven quartet budget](https://github.com/eliottcassidy2000/math/blob/f85763b56284712f48f071ad3825c89298005cc9/research/chebotarev-order-eleven-universal-four-point-exception-at-23.md) is seven reports for one arbitrary replacement. With feedback the sharp budget is **six**, using just one adaptive address, chosen from two possibilities. Times are random-access named orbit slots, not chronological readings; the projective chart is unknown.

Read the five fixed times **0,1,2,3,6**. If the first three reports have a repeated point, ignore both copies: the error has been spent on that pair. Let j be the surviving singleton time in {0,1,2}. Read time 5 if j=1, else time 4. The singleton, times 3 and 6, and the final choice form a good quartet. Three equal first reports are impossible with one error.

Otherwise normalize the first three reports to 0,1,∞ by a common projective chart. Call the normalized reports at 3 and 6 (r,t). If the five reports already determine the class, stop. Else read time **5** on precisely the four pairs **(10,16), (11,14), (12,22), (18,3)** and time **4** otherwise. Enumerate the possible class and projective chart matching all but one point; all remaining candidates have the same class.

To show five reads cannot suffice, follow any honest orbit for the first four reads of a proposed strategy. Choose a different inverse class matching its first three reported points, by sharp triple transitivity. It has at most one disagreement through the fourth report. Answer the fifth query with that alternative's point. The two different classes are then both consistent with the same adaptive transcript using at most one error. Earlier termination cannot help since the strategy can be padded with unused time slots.

## Exact finite certificate

After distinct first reports, each inverse class has exactly 64 eligible true ordered triples: 1 correct and 3×21 distinct triples with one replacement. Each determines the chart uniquely. Infinity is encoded as 23.

```js
const p=23, m=x=>((x%p)+p)%p,inv=x=>{for(let j=1;j<p;j++)if(m(x*j)===1)return j;throw x};
const det=(a,b)=>a===p?(b===p?0:1):b===p?-1:a-b;
function norm(x,a,b,c){if(x===c)return p;return m(det(x,a)*det(b,c)*inv(m(det(x,c)*det(b,a))));}
function denorm(y,a,b,c){for(let x=0;x<=p;x++)if(norm(x,a,b,c)===y)return x;throw y;}
const u=[2,3,4,9,13], pw=(u,i)=>{let x=1;for(let j=0;j<i;j++)x=m(x*u);return x};const Ss=u.map(x=>Array.from({length:11},(_,i)=>pw(x,i)));
function cases(idx){const out=[];for(let c=0;c<5;c++){const s=Ss[c], base=s.map(x=>norm(x,...idx.map(i=>s[i])));for(let i=0;i<3;i++)for(let r=0;r<=p;r++){const t=[0,1,p];if(r===t[i]&&i!==0)continue;t[i]=r;if(new Set(t).size<3)continue;out.push({c,error:+(r!==[0,1,p][i]),s:base.map(y=>denorm(y,...t))})}}return out;}

function step(s,q,r){
 return s.flatMap(x=>{const e=x.error+(x.s[q]!==r);return e<=1?[{...x,error:e}]:[]});
}
const classes=s=>new Set(s.map(x=>x.c)).size;
const states=cases([0,1,2]);
const special=new Set(["10,16","11,14","12,22","18,3"]);
let counts=[0,0,0], caught=0;
for(let r=0;r<=p;r++)for(let t=0;t<=p;t++){
 const s=step(step(states,3,r),6,t), n=classes(s);
 if(!n)continue;
 if(n===1){counts[0]++;continue;}
 const q=special.has([r,t].join())?5:4;
 counts[q===4?1:2]++;
 if(q===5&&Array.from({length:p+1},(_,a)=>classes(step(s,4,a))).some(x=>x>1))caught++;
 for(let a=0;a<=p;a++)if(classes(step(s,q,a))>1)throw [r,t,q,a];
}
for(let j=0;j<3;j++){
 const i=j===1?5:4, c=Ss.map(s=>norm(s[i],s[j],s[3],s[6]));
 if(new Set(c).size!==5)throw [j,i];
}
console.log(states.length,counts,caught); // 320, [242,136,4], 4
```

The 382 distinct-early-report branches thus split into 242 that finish at five reports, 136 handled at time 4, and 4 handled at time 5. This is for a marked observation, not a way to recover the named Frobenius from ordinary splitting types or a change to the abelian estimate.
