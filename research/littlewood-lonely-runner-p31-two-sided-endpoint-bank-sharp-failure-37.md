# The p=31 two-sided endpoint bank first fails at maximum speed 37

The [signed endpoint construction](https://github.com/eliottcassidy2000/math/blob/d9eee02799ec60c08b9f04cc7feada75dc22d3d0/research/lonely-runner-p31-signed-endpoint-cycle-gates.md) gives two candidate times for each moving runner. Testing both is **not sufficient**, even using exact distances rather than the conservative corridor conditions. The least possible maximum speed for this failure is **37**. At that cap, the unique speed set blocking all thirty candidates, in signed residue class order 1,…,15, is

    30, 33, 3, 27, 26, 37, 24, 8, 9, 10, 11, 19, 18, 14, 16.

It is not a lonely-runner counterexample: time 7/17 has minimum distance **2/17**, strictly greater than 1/16.

## Exact test and minimum search

A set missing a signed class is already cleared by the original grid, so the bank under test includes the grid t=a/31 as well as the two endpoint candidates in the occupied case. When all signed classes occur, every nonzero grid slot has one speed at distance 1/31, and the zero slot also fails. For v_i=x let a be its inverse modulo 31. At the two marked endpoints the numerator for a competitor y, in denominator 496x, is (16ax+15)y or (16ax−47)y. Reduce modulo 496x and take the circular distance from zero. A strict blocker has numerator less than 31x. The list below gives one actual blocking speed for each of the two endpoints of every source:

    [[33,27],[27,37],[16,14],[8,19],[10,37],[19,18],[14,27],[30,26],[26,37],[11,9],[9,26],[24,33],[26,33],[3,11],[30,18]].

For each exact maximum M=15,…,37 (skip 31), make one variable per signed class, with its possible speeds at most M. Require the class containing M to use M. A prospective source speed survives only if both of its endpoint voter lists still contain a possible blocking speed in another class. If a source has been fixed and a side can only be blocked by one class, intersect that class's domain with its compatible blockers. These two deletions are necessary conditions, and after closing them the remaining branching on one class is exhaustive. This leaves no solution below 37 and exactly one at 37. The [marked-observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivated retaining the actual quotient residues rather than treating a departed corridor as a failed endpoint. This is a failure of a finite list of times, not of the conjecture.

```js
const mod=(x,m)=>(x%m+m)%m,cls=r=>Math.min(r%31,31-r%31)-1;
const inv=[0];for(let r=1;r<31;r++){let a=1;while(a*r%31!==1)a++;inv.push(a);}
const at=function at(M) {
 const D=Array.from({length:15},()=>[]);for(let x=1;x<=M;x++)if(x%31)D[cls(x)].push(x);
 const F=new Map();for(const d of D)for(const v of d){
  const N=496*v,R=31*v,a=inv[v%31];let G=[[],[]];for(let i=0;i<15;i++){
   let u=0,l=0; if(i!==cls(v))for(let j=0;j<D[i].length;j++){const x=D[i][j],z=16*(a*x%31)*v;const f=mod(z+15*x,N),b=mod(z-47*x,N);
    if(Math.min(f,N-f)<R)u|=1<<j;if(Math.min(b,N-b)<R)l|=1<<j;}
   G[0].push(u);G[1].push(l);
  } F.set(v,G);
 }
 const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};let nodes=0,total=0,first;
 function go(A){nodes++;
  let changed=true;while(changed){changed=false;
   for(let i=0;i<15;i++){
    let B=A[i];for(let j=0;j<D[i].length;j++)if(B>>j&1){
      if(F.get(D[i][j]).some(row=>!row.some((x,k)=>x&A[k])))B^=1<<j;
    }
    if(!B)return;if(B!==A[i]){A[i]=B;changed=true;}
    if(pop(B)===1){
      const x=D[i][31-Math.clz32(B)];
      for(const row of F.get(x)){
        let at=-1;for(let k=0;k<15;k++)if(row[k]&A[k]){if(at!==-1){at=-2;break;}at=k;}
        if(at===-1)return;if(at>=0&&(A[at]&row[at])!==A[at]){A[at]&=row[at];changed=true;}
      }
    }
   }
  }
  let pos=-1,best=32;for(let i=0;i<15;i++){const k=pop(A[i]);if(k>1&&k<best){best=k;pos=i;}}
  if(pos<0){total++;first??=A.map((b,i)=>D[i][31-Math.clz32(b)]);return;}
  for(let j=0;j<D[pos].length;j++)if(A[pos]>>j&1){const B=A.slice();B[pos]=1<<j;go(B);}
 }
 const A=D.map(d=>(1<<d.length)-1);const k=cls(M);A[k]=1<<(D[k].length-1);go(A);return {M,nodes,total,first};
};
const rows=[];for(let m=15;m<=37;m++)if(m%31)rows.push(at(m));
const want=[30,33,3,27,26,37,24,8,9,10,11,19,18,14,16];
if(rows.slice(0,-1).some(r=>r.total)||rows.at(-1).total!==1||rows.at(-1).first.join()!==want.join())throw Error("endpoint minimum");
const hits=[[33,27],[27,37],[16,14],[8,19],[10,37],[19,18],[14,27],[30,26],[26,37],[11,9],[9,26],[24,33],[26,33],[3,11],[30,18]];
for(let i=0;i<15;i++)for(const [j,h] of [[0,15],[1,-47]]){
 const x=want[i],y=hits[i][j],N=496*x,a=inv[x%31];
 const q=mod((16*a*x+h)*y,N);
 if(!want.includes(y)||x===y||Math.min(q,N-q)>=31*x)throw Error("actual endpoint blocker");
}
if(Math.min(...want.map(x=>Math.min(7*x%17,17-7*x%17)))!==2)throw Error("safe time");
console.log(rows);
```
