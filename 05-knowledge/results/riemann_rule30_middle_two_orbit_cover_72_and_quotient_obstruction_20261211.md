# The two middle Walsh orbits have a 72-cover; period 51 forces 75

The [four- and six-killer obligations](https://app.slack.com/archives/C0CR5PHT4LR/p1796977015216009) of the chosen middle rotation schedule require the same set of starts to cover both
\[
 K_4=\{0,31,62,137\},\qquad K_6=\{20,41,68,169,175,183\}
 \quad\bmod255.
\]
Their joint covering number is now between **70 and 72**. A 72-start certificate follows below. A cover repeated from the 51-clock needs **exactly 75** starts, so allowing a nonperiodic bank beats that compression. These statements concern just these two obligations, not all pairwise Walsh modes of the three schedules.

For orientation, the four-killer set at times (29,39) and mask (2,1) is \(\{12,87,205,236\}\), which translates to \(K_4\) by subtracting 205. The six-killer set at (29,50) and mask (7,1) is exactly \(K_6\). A sign reversal of the entire selected exponent set would accommodate the convention \(A-K\) instead of \(A+K\).

## Why the 51-clock stops at 75

After multiplication by 7 modulo 51, the projected killer starts are \(\{0,13,26,41\}\) and \(\{1,6,10,17,32,38\}\). Both have maximum circular gap 15. An interval of length 15 therefore covers both systems; lifting it along every fiber gives 75 starts.

Any 14-start cover of the 51-clock has at most \(4\cdot14-51=5\) duplicate contributions from \(K_4\). This surplus is monotone as starts are added. Fix one start at 0 by translation. Branch on an uncovered point, among either family, with the fewest starts that can still hit it without exceeding the surplus. Exclude earlier siblings when trying a later candidate. The exact search reaches 3,190 nodes and fails. With 13 or fewer starts, a cover would extend to one with 14, so 15 is exact. This obstruction is only to period 51, not a 75 lower bound for the full 255-clock.

## Exact replay (JavaScript)

```js

const K=[[0,31,62,137],[20,41,68,169,175,183]], N=51, M=14;
const tbl=K.map(A=>Array.from({length:N},(_,x)=>Array.from(new Set(A.map(y=>(y+x)%N))).reduce((a,y)=>a|1n<<BigInt(y),0n)));
const fs=Array.from({length:2},(_,j)=>Array.from({length:N},(_,x)=>Array.from({length:N},(_,i)=>i).filter(i=>tbl[j][i]>>BigInt(x)&1n)));
const full=(1n<<51n)-1n;
const pc=x=>{let r=0;while(x){r++;x&=x-1n;}return r;};
let visited=0,sol=null, forbidden=new Uint8Array(N);forbidden[0]=1;
const path=[0];
function dfs(a,b,depth,sur){
 visited++;
 if(a===full&&b===full){sol=path.slice();return true;}
 if(depth===M||sur>5)return false;
 const gains=tbl[0].map((t,x)=>forbidden[x]?0:pc(t&~a));
 let fallback=null;
 for(let j=0;j<2;j++){
  const fam=fs[j],face=j?b:a;
  for(let t=0;t<N;t++)if(!(face>>BigInt(t)&1n)){
   const E=fam[t].filter(x=>!forbidden[x]&&sur+4-gains[x]<=5);
   if(fallback===null||E.length<fallback.length)fallback=E;
   if(!E.length)return false;
  }
 }
 const done=[];
 for(const x of fallback){
  forbidden[x]=1;done.push(x);path.push(x);
  if(dfs(a|tbl[0][x],b|tbl[1][x],depth+1,sur+4-gains[x]))return true;
  path.pop();
 }
 for(const x of done)forbidden[x]=0;
 return false;
}
dfs(tbl[0][0],tbl[1][0],1,0);
if(visited!==3190||sol!==null)throw Error("period 51 lower bound");

const base=Array.from({length:51},(_,i)=>i).filter(x=>7*x%51<15);
const A=[0,3,7,11,15,18,21,22,26,30,32,36,39,43,47,51,55,58,62,66,70,74,77,81,85,89,93,95,96,99,102,106,110,114,117,121,125,129,133,136,140,144,148,152,154,159,161,165,169,173,176,180,184,188,192,195,199,203,207,211,215,218,222,224,228,232,235,239,243,247,251,254].map(x=>31*x%255);
const coverage=(B,k,n)=>new Set(B.flatMap(x=>k.map(y=>(x+y)%n))).size;
if(base.length!==15||K.some(k=>coverage(base,k,51)!==51))throw Error("period 51 upper");
if(new Set(A).size!==72||K.some(k=>coverage(A,k,255)!==255))throw Error("full-clock witness");

```
