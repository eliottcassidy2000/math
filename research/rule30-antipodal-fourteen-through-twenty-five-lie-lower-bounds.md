# Twelve more fixed Rule 30 lower bounds and a two-moment asymptotic template

The [parametric window certificate](https://github.com/eliottcassidy2000/math/blob/be41143e64c46e4fca6f6b41ac0fd41819996644/research/rule30-parametric-antipodal-krawtchouk-window.md) reaches thirteen lies. Exact nonnegative Krawtchouk combinations give the following lower bounds for t=14 through 25, respectively:
```
75, 79, 83, 87, 92, 96, 100, 104, 108, 112, 116, 120.
```
They use only antipodality and the phase count 2^17. An optimizer suggested weights; the integer verification below is the proof. Each row is [t,excluded n,required distance,positive (degree,weight) list,integer capacity ceiling].

```js
const rows=[[14,74,29,[[2,20848057],[4,1060071],[70,1060071],[72,20848057],[74,100000000]],"51046"],[15,78,31,[[2,15853659],[4,731707],[74,731707],[76,15853659],[78,100000000]],"43657"],[16,82,33,[[2,12932605],[4,546448],[78,546448],[80,12932605],[82,100000000]],"39952"],[17,86,35,[[2,11000000],[4,428571],[82,428571],[84,11000000],[86,100000000]],"38016"],[18,91,37,[[2,34722222],[4,1388889],[88,2777778],[90,37500000]],"83904"],[19,95,39,[[2,21600000],[4,800000],[92,1600000],[94,24800000]],"57344"],[20,99,41,[[2,15934066],[4,549451],[96,1098901],[98,19230769]],"46400"],[21,103,43,[[2,12888889],[4,444444],[102,9333333]],"40675"],[22,107,45,[[2,10839161],[4,349650],[106,7342657]],"37335"],[23,111,47,[[2,9401709],[4,284900],[110,5982906]],"35288"],[24,115,49,[[2,8333333],[4,238095],[114,5000000]],"34026"],[25,119,51,[[2,7505071],[4,202840],[118,4259635]],"33280"]];
function C(n,k){
 if(k<0||k>n)return 0n;let r=1n;
 for(let i=1;i<=k;i++)r=r*BigInt(n+1-i)/BigInt(i);return r;
}
function K(n,j,i){
 let r=0n;for(let h=0;h<=j;h++)
  r+=(h%2?-1n:1n)*C(i,h)*C(n-i,j-h);
 return r;
}
for(const [t,n,d,W,expected] of rows){
 const P=i=>W.reduce((s,[j,w])=>s+BigInt(w)*K(n,j,i),0n);
 let M=P(d);
 for(let i=d;i<=n-d;i++)if(P(i)>M)M=P(i);
 if(W.some(([j,w])=>(j&1)||w<0)||M>=0n||2n*P(0)+131070n*M>=0n
  ||(2n+2n*P(0)/(-M)).toString()!==expected)throw Error(t);
}
```

There is also a simple certificate with no search for larger budgets. For any n,d put s=n−2d≥0. The identity K_2(i)=[(n−2i)²−n]/2 gives P(i)≤(s²−n)/2 on the entire antipodal distance window. Whenever s²<n, the size is at most 2+2n(n−1)/(n−s²). For instance with d=2t+1 and n=4t+2+floor(sqrt(2t+1)), we have s²≤n/2, and the ceiling is at most 4n−2. Thus such lengths are ruled out whenever 4n−2<2^17. The table is stronger in its own range; the one-polynomial bound gives a growing excess over 4t+2 without compiling more coefficients. None of these are matching upper bounds.
