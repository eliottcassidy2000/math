# Exact one-axis overlap at all tail orders for a Witt rectification pencil

The [two-box one-tail rule](https://github.com/eliottcassidy2000/math/blob/a73c78d03204ccd859a7c81e14ff850e739a26d3/research/witt-rectification-exact-two-box-one-tail-overlap.md) keeps both physical axes but only one tail. Here keep **all tail powers** and any number of distinct translations of the same pencil, imposing the physical ceiling on one fixed slot in each frame.

Dehomogenize y=1, so fixed weight D in heads x,y of weight one and tails A,B of weight p becomes polynomials in x,A,B of weight at most D. Shift A by λ f(x) and B by λ g(x), with deg f≤p and 0<deg g=d<p, for a distinct bank of field elements λ. The λ frame imposes x,A degree ceiling M_λ (B ignored). An optional common B-exponent ceiling T is allowed. For each A exponent i and remainder 0≤s<d put
```
L_λ=floor((M_λ−pi−s)/d).
```
Omit any block with a negative L_λ. For each n≥0 with pi+s+dn≤D, set
```
t=min(T,floor((D−pi−s−dn)/(p−d)));
q=max(0,n−t);  r_λ=max(0,n−L_λ).
```
Sum max(0,n+1−q−Σr_λ) over the blocks.

The own-slot A-translation and its inverse preserve the x,A degree filtration, since deg f≤p, and commute with the B-translation. Hence strip it out of each tested ceiling. The A exponent is now an independent register. Writing z=g(x), the k[z]-basis 1,x,…,x^(d−1) of k[x] is exact for x-degree: x^s g(x)^j has leading degree s+dj. In binary degree n in (z,B), physical weight is pi+s+dn+(p−d) times the B exponent (that is, pi+s+dn+(p−d)k for B^k). This imposes divisibility by z^q. The λ-shifted z-degree ceiling says the shifted form is divisible by B^r_λ, or the original form by (B−λz)^r_λ. These are independent, distinct linear factors. A basis is x^s A^i times their product (including z^q), times binary monomials of the remaining degree. Substitute z=g(x) and homogenize in y. This counts every direction and constructs it at the same time.

At p=5,d=2,D=20 and ceiling 8, one, two, three and five distinct shifts leave 47, 37, 33 and 31 directions. This does not impose the opposite physical slot ceiling or the original vanishing gates.

## Direct rank check
```js
function formula(p,d,D,caps,Bcap=Infinity){
 let ans=0;
 for(let i=0;i*p<=D;i++) for(let s=0;s<d;s++){
  const L=caps.map(M=>Math.floor((M-p*i-s)/d));
  if(L.some(x=>x<0))continue;
  for(let n=0;d*n+s+p*i<=D;n++){
   const t=Math.min(Bcap,Math.floor((D-s-p*i-d*n)/(p-d)));
   ans+=Math.max(0,n+1-L.reduce((a,b)=>a+Math.max(0,n-b),0)-Math.max(0,n-t));
  }
 }return ans;
}
function direct(p,d,D,caps){
 const mod=x=>(x%p+p)%p;
 const N=D+1;const add=(m,k,a)=>{const c=mod((m.get(k)||0)+a);if(c)m.set(k,c);else m.delete(k)};
 const G=new Map([[d,1],[1,1],[0,1]]);const powers=[new Map([[0,1]])];
 const mul=(P,Q)=>{const R=new Map;for(const[i,a]of P)for(const[j,b]of Q)add(R,i+j,a*b);return R;};
 for(let i=1;i*p<=D;i++)powers.push(mul(powers.at(-1),G));
 const inv=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).find(j=>mod(i*j)===1));
 let cols=0;const piv=new Map;
 for(let a=0;a*p<=D;a++)for(let b=0;(a+b)*p<=D;b++)for(let x=0;x+(a+b)*p<=D;x++){
  const row=new Map;cols++;
  for(let l=0;l<caps.length;l++){
   let choose=1;
   for(let j=0;j<=b;j++){for(const [g,c]of powers[j])if(p*a+x+g>caps[l])
    add(row,x+g+N*((b-j)+N*(a+N*l)),c*choose*(l**j));
    choose=choose*(b-j)/(j+1);
   }
  }
  while(row.size){const i=Math.min(...row.keys()),v=row.get(i),old=piv.get(i);
   if(!old){piv.set(i,row);break;}
   for(const [k,c]of old)add(row,k,-v*inv[old.get(i)]*c);
  }
 }return cols-piv.size;
}
let checks=0;
for(const [p,d]of [[5,2],[7,2],[7,4],[11,4]])
 for(let D=0;D<=2*p;D++)for(let l=1;l<=Math.min(p,5);l++)for(let q=0;q<5;q++){
 const caps=Array.from({length:l},(_,j)=>(3*q+13*j+D)%(D+1));
 if(formula(p,d,D,caps)!==direct(p,d,D,caps))throw Error([p,d,D,caps]);
 checks++;
}
console.log(checks); // 1600
```
