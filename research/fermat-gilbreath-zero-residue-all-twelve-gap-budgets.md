# Residue-zero prime runs with a budget of 12-gaps

In an actual consecutive-prime run starting at an odd prime, allow full gaps 2,4,6,8,10 and at most B gaps of 12. Require the adjacent absolute half-gap differences all to be 0 mod 3. The exact fully admissible ceilings at B=0,1,2,3,4 are **4,8,9,11,14**; they stay at 14 for every B≥4. All are unconditional upper bounds on actual prime runs, but only 4 and 8 have attained witnesses here. The two 9-site templates have **no actual consecutive-prime start through 2 billion**. The known 8-site example starts at 97773421, so the two-defect actual ceiling on this range is exactly eight. The [one-defect proof](https://github.com/eliottcassidy2000/math/blob/60f3a1fc5d81d7aca8d6bf50ba6192ee6c402e4d/research/fermat-gilbreath-one-gap-twelve-common-residue-ceilings-and-witness.md) gives that example.

## Small reduction rather than a 19# scan

The half-gaps are all equal mod 3. Three primes greater than 3 exclude a nonzero common half-gap residue, since it would make their actual residues cover 3. Thus long runs use only full gaps 6 and 12. In units of 6, steps are 1 or 2. For primes above 7, remove a residue mod 5 and mod 7; by simultaneous translation these can both be zero. Cut wherever two consecutive indices are missing. The wheel through 5 and 7 has components of four and twenty sites. Every allowed path lies in one component. Check each path against the only further primes that can fill a component of at most twenty sites: 11,13,17,19. The normalized path counts at the ceilings for B=0,1,2,3,4,5,6,7 are respectively 1,1,2,2,2,3,5,7. An unrestricted budget uses the same finite path search and gives seven 14-site templates.

For B=2 one can read the two shapes directly. Nine sites require eleven indices with a pair skipped, since ten successive indices give every mod-5 class at least twice. The omitted pair must be one of (1,6), (2,7), (3,8), (4,9). In the middle two cases no unique class mod 7 is removed, so only the first and last, which are reflections, work. All six marked-prime tuples through 2 billion are spoiled by extra interior primes. The two missed *step-six lattice* sites are forced composite by 5, but off-lattice sites can still be prime. This is the first actual-prime obstruction not seen by the small component count. Starts at 3,5,7 are each settled by the consecutive prefix up to 13: at 3, the gaps 2,2 cannot extend by 4; at 5 or 7, the next two gaps already have different residues. Trial division certifies the finite scan; the loops include all phases in the CRT class. Dickson plus guards would attain the wheel ceilings without the height restriction.

## The other two residues, to three defects

The signed residue rule is not inherited by inserting a site. Using the same stateful path search as the one-defect proof, including arbitrarily skipped wheel survivors but their actual gap, the residues 1 and 2 remain at **33 and 7** for both B=2 and B=3. These are exact admissible and unconditional upper bounds, not assertions of new actual prime runs. All low-start exceptions (at or below the last used prime 29) are directly tested via the prime prefix through 1000.

## Replay

```js

const traces=[];let w=[];
for(let x=16;x<=48;x++)if(x%5&&x%7){
 if(w.length&&x-w.at(-1)>2){traces.push(w);w=[];}w.push(x);}
traces.push(w);
const ans=Array.from({length:21},()=>({n:0,V:new Set()}));
for(const w of traces)for(const s of w){
 function go(l,B){
  if([11,13,17,19].some(p=>new Set(l.map(x=>x%p)).size===p))return;
  for(let k=B;k<ans.length;k++){let a=ans[k];if(l.length>a.n){a.n=l.length;a.V.clear();}
    if(l.length===a.n)a.V.add(l.map(x=>x-l[0]).join());}
  const z=l.at(-1);for(const d of [1,2])if(w.includes(z+d))go([...l,z+d],B+(d===2));
 }
 go([s],0);
}
if(ans.slice(0,8).map(a=>a.n).join()!=="4,8,9,11,14,14,14,14"||
 ans.slice(0,8).map(a=>a.V.size).join()!=="1,1,2,2,2,3,5,7"||ans.at(-1).n!==14||ans.at(-1).V.size!==7)throw Error("frontier");


const ps=[];for(let p=2;p<=45000;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
function prime(x){if(x<2)return false;for(let p of ps){if(p*p>x)return true;if(x%p===0)return false;}
 throw Error("trial bound");}
const answer=[];
for(const key of ans[2].V){
 const O=key.split(",").map(x=>6*Number(x)),span=O.at(-1),cuts=[];
 for(let o=2;o<span;o+=2)if(!O.includes(o))cuts.push(o);
 let a=[0],m=1;
 for(let p of [2,3,5,7,11,13,17]){
  const good=Array.from({length:p},(_,r)=>O.every(o=>(o+r)%p)),W=[];
  for(const t of a)for(let j=0;j<p;j++){let u=t+j*m;if(good[u%p])W.push(u);}
  a=W;m*=p;
 }
 const screens=ps.slice(7,20).map(p=>[p,Array.from({length:p},(_,r)=>O.every(o=>(o+r)%p))]);
 for(let S=0;S<=2e9;S+=m)for(let r of a){const s=S+r;if(s<=19||s>2e9)continue;
  if(screens.every(([p,v])=>v[s%p])&&O.every(o=>prime(s+o)))answer.push([s,cuts.filter(o=>prime(s+o))]);
 }
}
if(answer.length!==6||answer.some(([,x])=>!x.length))throw Error("consecutive-prime sieve");
const small=Array.from({length:150},(_,i)=>i).filter(x=>x>2&&prime(x));
for(let i=0;small[i]<=19;i++){
 const g=small.slice(i+1,i+9).map((x,j)=>x-small[i+j]);
 if(g.length===8&&Math.max(...g)<=12&&g.filter(x=>x===12).length<=2&&g.every(x=>(x-g[0])%6===0))throw Error("small actual witness");
}

```

```js
const search=B=>{

const P=9699690,A=new Uint8Array(P);for(const p of [2,3,5,7,11,13,17,19])for(let j=0;j<P;j+=p)A[j]=1;
const prime=p=>p>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const ps=Array.from({length:500},(_,i)=>i).filter(p=>p>=23&&prime(p));
function dp(v,c,rec=false) {
const L=7*(B+1),D=new Uint16Array(v.length*L),prev=rec?new Int32Array(v.length*L).fill(-1):null;
let best=1,end=-1;
for(let j=1;j<v.length;j++)for(let i=j-1;i>=0&&v[j]-v[i]<=12;i--){
 const d=(v[j]-v[i])/2,u=+(d===6);
 for(let b=u;b<=B;b++){const dest=j*L+7*b+d;let z=b===u?2:0,pred=-1;
 for(let h=1;h<=6;h++)if(Math.abs(d-h)%3===c){const k=i*L+7*(b-u)+h;if(D[k]&&D[k]+1>z){z=D[k]+1;pred=k;}}
 if(z>D[dest]){D[dest]=z;if(rec)prev[dest]=pred;}
 if(z>best){best=z;end=dest;}
 }}
if(!rec)return best;let w=[];if(end<0)return [best,[v[0]]];
while(end>=0){const x=v[Math.floor(end/L)];w.push(x);if(prev[end]<0)w.push(x-2*(end%7));end=prev[end];}
return [best,w.reverse()];
}
function* init(){for(let x=23;x<=P+1;x+=2)if(!A[x%P])yield x;}
function split(seq,put){let v=[],f=[];for(const x of seq){let d=x-v.at(-1);if(d>12){if(v.length>=2)put(v);v=[];f=[];}if(d===12){if(f.length===B){if(v.length>=2)put(v);if(B===0){v=[];}else{let u=f.shift();v=v.slice(u);f=f.map(j=>j-u);}}if(B)f.push(v.length);}v.push(x);}if(v.length>=2)put(v);}
const C=new Map();function norm(v){return v.map(x=>x-v[0]);}
split(init(),w=>{let v=norm(w);C.set(v.join(),v);});
const out=[];
for(let c=0;c<3;c++){
 const Q=[...C.values()].map(v=>[dp(v,c),v]).sort((a,b)=>a[0]-b[0]);let best=0,witness=[],seen=new Set(),top=19;
 while(Q.length){const [k,v]=Q.pop();if(k<=best)continue;const key=v.join();if(seen.has(key))continue;seen.add(key);if(v.length>=500)throw Error("extend prime list");const p=ps.find(p=>p<=v.length&&new Set(v.map(x=>x%p)).size===p);
 if(!p){[best,witness]=dp(v,c,true);continue;}
 top=Math.max(top,p);
 for(let r=0;r<p;r++)split(v.filter(x=>x%p!==r),w=>{let z=norm(w),n=dp(z,c);if(n>best)Q.push([n,z]);});
 }
 out.push({c,best,witness,top,n:seen.size});
}
return out;
};
for(const B of [2,3]){
 const r=search(B);
 if(r.map(x=>x.best).join()!==(B===2?"9,33,7":"11,33,7"))throw Error("marked ceilings");
 const primes=Array.from({length:1001},(_,i)=>i).filter(x=>x>2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,i)=>i+2).every(d=>x%d));
 for(let i=0;primes[i]<=29;i++)for(let c=0;c<3;c++){
  let h=0,b=0,len=1;for(let j=i+1;j<primes.length;j++){let d=primes[j]-primes[j-1];if(d>12||(d===12&&++b>B)||(h&&Math.abs(d/2-h)%3!==c))break;h=d/2;len++;}
  if(len>r[c].best)throw Error("small-prime exception");
 }
}
```
