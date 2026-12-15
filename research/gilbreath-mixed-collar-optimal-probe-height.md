# A third appended height lowers the sharp interrogation ceiling from 34 to 26

Use the [twelve exact continuation states](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md), indexed by (H,u,v), where H=0,4,8 and u,v are binary. Each reset experiment appends at most L known nonnegative even heights and reports whether the final apex exceeds four. **For L=2 the least possible ceiling on the appended heights is 34; for L=3 it is 26. Both ceilings attain the optimal four adaptive experiments.** This is a finite exact comparison; no claim about longer words or admissible prime extensions.

The two-site menu at ceiling 32 cannot separate (4,0,1) from (4,1,0). The three-site menu at 24 still confounds that pair, and also (0,0,1) with (4,0,0). Enumerating the bounded alphabets is exhaustive because heights are restricted to even integers. The following replay checks the lower witnesses and a four-experiment tree at each optimal ceiling. A node is [probe, safe-subtree, breach-subtree]. Null means stop.

```js
const E=[];
for(const h of [0,4,8])for(const u of [0,1])for(const v of [0,1])
  E.push([4*v,4*(u^v),2,2,2,0,2,0,0,0,2,2,0,2,2,0,2,2,h]);
function step(E,x){let a=[x];for(const y of E)a.push(Math.abs(a.at(-1)-y));return a;}
const cap=(i,w)=>+(w.reduce(step,E[i]).at(-1)>4);
function aliases(B,L,i,j,w=[]){
 if(w.length && cap(i,w)!==cap(j,w)) throw Error("separated");
 if(w.length<L)for(let x=0;x<=B;x+=2)aliases(B,L,i,j,[...w,x]);
}
aliases(32,2,5,6);
aliases(24,3,5,6);
aliases(24,3,1,4);
const leaf=w=>[w,null,null];
const tree2=[[0], [[0,22], [[4,26],leaf([8,34]),leaf([0,26])],
                            [[4,26],leaf([0,18]),leaf([8,30])]],
                   [[0,16],null,[[0,20],leaf([6,34]),null]]];
const tree3=[[0], [[0,22], [[0,26,8],leaf([0,26]),leaf([4,22])],
                            [[0,22,8],leaf([4,26]),leaf([0,0,26])]],
                   [[0,0,24],null,[[0,20],leaf([0,24,10]),null]]];
function check(T,B,L){
 const seen=new Set;
 for(let i=0;i<12;i++){
  let t=T,key="";
  while(t){const [w,a,b]=t;
    if(!w.length||w.length>L||w.some(x=>x<0||x>B||x%2))throw Error("probe");
    const bit=cap(i,w);key+=bit;t=bit?b:a;
  }
  if(key.length>4||seen.has(key))throw Error("not separated");seen.add(key);
 }
}
check(tree2,34,2);check(tree3,26,3);
```

The number of answers remains four because twelve states need at least four binary outcomes in the worst case. The new saving is in the largest height used to distinguish them, not the number of questions. Like the [contiguous-sum moving cut](https://github.com/eliottcassidy2000/math/blob/6dcb7ac51191764a2042f1d86fd9ffa57ca5b9ef/research/gilbreath-248-gap-moving-cut-exact-two-counts.md), keeping the allowed physical operations explicit changes the optimal budget. The read-once majority frontier is a complementary example in which shape alone does not change the budget; here the extra fold changes the available observations.
