# Sharing the first noiseless read costs a third new site in the installed pool

The [two-site extension result](https://github.com/eliottcassidy2000/math/blob/78733838c7bfe63b6859c746cc6296cac0f689ab/research/euler-cap-twelve-calibrated-pool-extension.md) says the named ten-site self-calibrating pool needs two additional sites to meet both optimal deadlines (five reads with phase known, six with phase unknown). If the **same physical first query** must work in both modes, then the installed pool needs exactly **three** new sites. Add **0,17,60** and start at **60**. The guarantee assumes the phase availability is known by the time the second query is chosen.

A proposed common first coordinate $p$ must itself split the 32 normalized shapes 16:16, and both halves must admit four further balanced queries in the usual coordinates. For the unknown-phase task its first answer leaves all 32 shapes possible; test five more balanced queries on relative columns $b_j+b_p$, since the phase is then determined conditional on the shape. The tested root is constant on those relative candidates and cannot recur. Both branch tests use the same prepared pool but may have different subsequent query orders.

No zero- or one-site addition reaches the known-phase deadline. Exactly 91 two-site additions do, as in the linked census. The replay below checks every root in each and finds none serving both deadlines. The indicated triple passes both tests. This is a nested-bank result; it does not rule out a smaller jointly rooted pool with different original sites.

~~~js
const W=[...A.values()], K=[57,31,132,11,156,149,23,107,69,95];
const V=Array.from({length:165},(_,j)=>W.reduce((s,w,i)=>s|((w[j]>>1&1)<<i),0));
function pc(x){let n=0;for(;x;x&=x-1)n++;return n}
function split(Q,S,mask){
 const no=new Set();
 function f(s){
   if(pc(s)<=1)return true;
   if(no.has(s))return false;
   for(const j of Q){
     const a=s&(V[j]^mask),b=s^a;
     if(pc(a)*2===pc(s)&&f(a)&&f(b))return true;
   }
   no.add(s);return false;
 }
 return f(S);
}
function common(Q,p){
 const m=V[p];
 return pc(m)===16&&split(Q,m,0)&&split(Q,~m,0)&&split(Q,-1,m);
}
let count=0;
for(let i=0;i<165;i++)if(!K.includes(i)){
 if(split([...K,i],-1,0))throw Error("too-small extension");
 for(let j=i+1;j<165;j++)if(!K.includes(j)){
   const Q=[...K,i,j];
   if(!split(Q,-1,0))continue;
   count++;
   if(Q.some(p=>common(Q,p)))throw Error("two-site common root");
 }
}
if(W.length!==32||count!==91||!common([...K,0,17,60],60))
 throw Error("bad census or upper witness");
~~~

This is a finite decision-tree calculation for the admissible cap-twelve source shapes, not a claim that they are realized by actual prime runs.
