# The dyadic mod-8 Pascal density is not a typical-row constant

**Dec 12, 2026.** At fixed Pascal weights modulo 8, the average probability that one independent random \(m\)-bit rank forces another tends to \(13/27\), derived in [the pair-density calculation](./pascal-forced-ranks-random-digit-density.md) and independently by [Lagrange](https://github.com/eliottcassidy2000/math/commit/85cfbeaf45a2adc01e88a932c6493b0db8ca0c5c5f). But the normalized size of an individual random carrier does **not** concentrate at that mean. The limiting random row fraction \(V\) has
\[
 \mathbb EV=\frac{13}{27},\qquad
 \operatorname{Var}V=\frac{692156}{8333199}.
\]
Let \(\alpha\) be the source rank normalized to \([0,1]\). The maximum *deficit relative to the order bound*, \(\alpha-V\), is exactly \(1/6\), attained by the bit stream \(1000\cdots\). Its mean is \(1/54\). These are row-specific results, not a new claim for arbitrary arrow weights.

## Condition on the digits of the source

Use the finite borrow automaton. Denote the transient states by 0 (no token), A (one fresh token), and B (one expiring token). For a fixed infinite source stream let \((V_0,V_A,V_B)\) be the conditional probabilities of accepting a uniform independent target eventually, starting in these states. Write primes for the corresponding values on the tail. The two maps, conditioned on the first source bit, are
\[
\begin{array}{c|cccc}
 & V_0 & V_A & V_B & \alpha\\ \hline
0 & V'_0/2 &(1+V'_B)/2 &(V'_A+V'_0)/2 &\alpha'/2\\
1 &(V'_A+V'_0)/2 &1 &(1+V'_A)/2 &(1+\alpha')/2.
\end{array}
\]
Here \(V=V_0\). The maps follow by checking the two possible target digits in each state. For any fixed source, from any transient state at least one of the four two-digit target choices absorbs: from A a safe choice is immediate; from B choose A or safe; from 0 either a source zero allows rejection, or two source ones allow entry to A and then safe absorption. In particular these conditional probabilities are uniform limits of the corresponding finite row counts with error at most \((3/4)^{\lfloor m/2\rfloor}\). All formulas respect the bit stream itself, including the choice of terminating expansion at a dyadic number.

The system for all first and second moments is linear after augmenting the vector by a final coordinate one. Taking two independent target reads but the **same** source stream gives \(\mathbb E V_0^2=32395/102879\). The rational solver below also gives \(\operatorname{Cov}(V,\alpha)=829/10017\) and \(\mathbb E(\alpha-V)^2=19919/16357761\). Independent source choices in the two reads would instead erase this row information.

## Sharp worst deficit

Set \(D=\alpha-V_0,\ G_A=1-V_A,\ G_B=1-V_B\). The order bound for state zero gives \(0\le D\le\alpha\). The following three inequalities are invariant under prepending a source bit:
\[
              D\le\tfrac16,\qquad D+G_A\le\tfrac13,\qquad D+G_B\le\tfrac23.
\]
For bit zero, \(D=D'/2\), \(D+G_A=(D'+G_B')/2\), and
\[
 D+G_B=\tfrac12(1+D'+G_A'-V'_0)\le\tfrac23.
\]
For bit one, \(D=(D'+G_A')/2\), \(G_A=0\), and \(D+G_B=(D'+2G_A')/2\le1/3\). The all-zero tail has \(D=0,G_A=1/3,G_B=2/3\) and satisfies all three bounds. Prepend any finite prefix and take the uniform limit to prove them for every source. Prepending a single one to that tail gives \(D=1/6\), as claimed. Thus the average deficit understates a real and sharp single-row loss.

## Exact moment replay

```js
const A=[
 [[1,0,0,0,0],[0,0,1,0,1],[1,1,0,0,0],[0,0,0,1,0],[0,0,0,0,2]],
 [[1,1,0,0,0],[0,0,0,0,2],[0,1,0,0,1],[0,0,0,1,1],[0,0,0,0,2]]
];
const g=(a,b)=>{if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a;};
function f(a,b=1n){if(b<0n){a=-a;b=-b;}const z=g(a,b);return [a/z,b/z];}
const plus=([a,b],[c,d])=>f(a*d+b*c,b*d), mul=([a,b],[c,d])=>f(a*c,b*d), neg=([a,b])=>[-a,b];
const pp=[];for(let i=0;i<5;i++)for(let j=i;j<5;j++)pp.push(i*5+j);
const known=pp.pop(), L=pp.length;
const mat=pp.map((ij,row)=>{
 const i=Math.floor(ij/5),j=ij%5,out=Array(L+1).fill(0n);out[row]=8n;
 for(const m of A)for(let a=0;a<5;a++)for(let b=0;b<5;b++){
  const id=Math.min(a,b)*5+Math.max(a,b),v=BigInt(m[i][a]*m[j][b]);
  if(id===known)out[L]+=v;else out[pp.indexOf(id)]-=v;
 }return out.map(x=>f(x));
});
for(let j=0;j<L;j++){
 const i=mat.findIndex((r,i)=>i>=j&&r[j][0]);
 if(i<0)throw Error("nonunique");
 [mat[j],mat[i]]=[mat[i],mat[j]];
 const coeff=f(mat[j][j][1],mat[j][j][0]);mat[j]=mat[j].map(x=>mul(x,coeff));
 for(let k=0;k<L;k++)if(k!==j){const c=neg(mat[k][j]);mat[k]=mat[k].map((x,i)=>plus(x,mul(c,mat[j][i])));}
}
const get=(i,j)=>mat[pp.indexOf(i*5+j)][L], str=x=>x.join("/");
const v=get(0,0),m=get(0,4),a=get(3,4),cross=get(0,3);
console.log({m:str(m),v:str(v),var:str(plus(v,neg(mul(m,m)))),rankCov:str(plus(cross,neg(mul(m,a)))),defectSecond:str(plus(plus(get(3,3),v),neg(mul(f(2n),cross)))),defectMean:str(plus(a,neg(m)))});
```
