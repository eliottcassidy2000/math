# Complete late-mode extension budget for the installed ten-site pool

The [global prepared-pool census](https://github.com/eliottcassidy2000/math/blob/a6ac64b8f8767806a59258c7dd95412b0d31b81f/research/gilbreath-cap-twelve-maximum-shared-mode-query-prefix.md) proves that at most three queries can be shared before learning whether the starting phase will be supplied, while retaining deadlines five and six. Here the physical pool
~~~
57,31,132,11,156,149,23,107,69,95
~~~
is already installed, and we may only add sites. The exact number of additional sites for shared prefixes of lengths $0,1,2,3$ is **2,3,4,4**, respectively. The first two numbers are the [separate-mode extension](https://github.com/eliottcassidy2000/math/blob/78733838c7bfe63b6859c746cc6296cac0f689ab/research/euler-cap-twelve-calibrated-pool-extension.md) and [common first query extension](https://github.com/eliottcassidy2000/math/blob/647642566bf9dde3a42285940996584665c90ec7/research/euler-cap-twelve-shared-first-read-extension.md). For the last two, adding **35, 86, 90, 129** already supports a three-query shared prefix. No triple of extra sites supports a two-query prefix.

The finite test is the paired-set recursion from the global census: an unrevealed query must bisect both phase-conditioned candidate sets separately, and after the reveal both separate and joint perfect trees must be feasible. Exhausting all triples of extra sites leaves 17,761 physical triples with separate deadlines; 1,067 share one query and none shares two. These are physical site triples, not equivalence classes under complementary cuts.

## Replay

Use A from the certified 32-shape wheel enumeration. The helpers are the same balanced split tests as in the global census; no bound from the global pool size is substituted for the nested computation.

~~~js
const W=[...A.values()],V=Array.from({length:165},(_,j)=>W.reduce((s,w,i)=>s|((w[j]>>1&1)<<i),0));
const norm=m=>m&1?~m:m, pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function mk(C){
 const M=new Map();
 function f(s){const n=pc(s);if(n<=1)return true;if(M.has(s))return M.get(s);
  for(const m of C){const a=m&s;if(pc(a)*2===n&&f(a)&&f(s^a)){M.set(s,true);return true;}}
  M.set(s,false);return false;}
 return f;
}
function prefix(bank,k){
 const C=[...new Set(bank.map(j=>norm(V[j])))].filter(Boolean), M=new Map(),N=new Map(), f=mk(C);
 if(!f(-1))return false;
 function sp(a,b){
  if(!b)return f(a);if(!a)return f(b);
  const n=pc(a)+pc(b),key=[a,b].join();if(M.has(key))return M.get(key);
  for(const m of C){const z=a&~m,w=b&m;
   if(2*(pc(z)+pc(w))===n&&sp(z,w)&&sp(a^z,b^w)){M.set(key,true);return true;}
  }
  M.set(key,false);return false;
 }
 function go(a,b,k){
  if(!k)return f(a)&&f(b)&&sp(a,b);
  const key=[a,b,k].join();if(N.has(key))return N.get(key);
  for(const m of C){const z=a&~m,w=b&m;
   if(2*pc(z)===pc(a)&&2*pc(w)===pc(b)&&go(z,w,k-1)&&go(a^z,b^w,k-1)){
    N.set(key,true);return true;}
  }
  N.set(key,false);return false;
 }
 return go(-1,-1,k);
}

const I=[57,31,132,11,156,149,23,107,69,95];
const U=Array.from({length:165},(_,j)=>j).filter(j=>!I.includes(j));
let separate=0,one=0,two=0;
for(let a=0;a<U.length;a++)for(let b=a+1;b<U.length;b++)for(let c=b+1;c<U.length;c++){
 const B=[...I,U[a],U[b],U[c]];
 if(!prefix(B,0))continue;
 separate++;if(prefix(B,1))one++;if(prefix(B,2))two++;
}
if(W.length!==32||separate!==17761||one!==1067||two!==0||
   !prefix([...I,35,86,90,129],3))throw Error([separate,one,two]);
~~~

This is a finite noiseless source-decoding problem on the admissible cap-twelve templates only.
