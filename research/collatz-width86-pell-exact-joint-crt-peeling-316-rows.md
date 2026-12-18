# Exact joint CRT peeling adds four width-86 Pell rows

The [joint CRT peeling rule](https://github.com/eliottcassidy2000/math/blob/fb8a2ba99928a18dbb35088f6b952b55e52c1880/research/collatz-pell-square-clock-global-crt-row-peeling.md) removes a row only when **every assignment to the other retained row periods** can be extended across it, for any nondegenerate tape coefficients. Its curve bound certifies 312 rows. Replacing a failed curve test by an exact local character test certifies **316** simultaneous drops from the same 3242-prime bank, leaving 2926 rows. At the resulting fixed point no further row satisfies the universal single-row extendability test on the conservative period inventory, even if zero is accepted. This is not a minimality statement for a specified tape or for eliminations that handle multiple rows jointly.

| Prime added to the deletion bank | Full squared period \(b\) | Remaining private period \(h\) |
|---:|---:|---:|
| 8837 | 4418 | 47 |
| 17957 | 8978 | 67 |
| 21317 | 10658 | 73 |
| 27847 | 13924 | 59 |

The usual guard primes 8191 and 17443 and every actual degenerate row must still be retained. The four new rows are for **nonzero** squares. No new width-86 prefix is excluded.

## Exact replacement for the curve test

At row \(p\) put \(b=\operatorname{ord}_p(\epsilon)/\gcd(2,\operatorname{ord}_p(\epsilon))\) for \(\epsilon=5+2\sqrt6\). With the conservative prior phase constraints absorbed, let \(h_0\) be the unconstrained remaining squared period for that row. Fixing all other phase residues costs the lcm of their periods, and the private squared period becomes \(h=h_0/\gcd(h_0,L_{\rm other})\). The fixed residue selects one of the \(b/h\) progressions \(e=e_0+j(b/h)\bmod b\) in the original squared orbit. Inspect all those progressions, not a convenient representative.

For each progression form its distinct values \(w=v(e)^2\). Divide the nondegenerate equation by \(\alpha\). For every \(c=\beta/\alpha\notin\{0,-5/6\}\), both signs of the character of \(w+c\) must occur, unless the weaker test allows zero and one of these values is zero. This tests both possible square classes of \(\alpha\), and is exact for uniform local extension across the stipulated inventory. It is independent of the particular trace or integer parameter values on any other row. Once the row is removed, the domain left by the other rows can only become less restrictive, so all rows listed in the same pass can be removed in an arbitrary order, and later restored in reverse order.

Two remaining near misses demonstrate why one cannot replace the coset test by its size. At 19207 the seven-point private coset \(e_0=0\), with \(c=24\), supplies only the positive sign. At 27437 the 19-point private coset \(e_0=1\), with \(c=14974\), supplies only the negative sign. Neither has a zero for the listed ratio. Appropriate choices of the square class of \(\alpha\) are therefore genuinely obstructed in those local cosets. We do not assert those ratios and phases occur together in an actual linked tape.

The [zero-aware local enlargement](https://github.com/eliottcassidy2000/math/blob/06b0a2fac20db1af406025f12946db7a073edf4b/research/collatz-width86-pell-zero-aware-skip-and-padic-lift.md) concerns the larger coset before fixing the other rows. It does not itself enlarge the 312-row joint curve bank; the four gains above come from exact checking on the smaller cosets.

## Exact replay

~~~js
"use strict";
function clock(Pmax){
 const mul=([x,y],[z,t],p)=>[(x*z+6*y*t)%p,(x*t+y*z)%p];
 const pw=(e,p)=>{let b=[5,2],a=[1,0];for(;e;e>>=1,b=mul(b,b,p))if(e&1)a=mul(a,b,p);return a;};
 const test=(a,p)=>{let b=(p-1)/2,x=1;for(;b;b>>=1,a=a*a%p)if(b&1)x=x*a%p;return x===1;};
 const gcd=(a,b)=>b?gcd(b,a%b):a,ps=[]; for(let p=2;p<=Pmax;p++)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
 const R=[];
 for(const p of ps){if(p<7)continue;const norm=p-(test(6,p)?1:-1);let o=norm;for(let q of ps){if(q>o)break;while(o%q===0&&pw(o/q,p).join()==="1,0")o/=q;}
 let gg=1;for(const q of [2,3,1523,1614721]){while(o%(gg*q)===0&&(q===2||q===3||gg%q!==0))gg*=q;}
 const idx=norm/o*gg, d=idx, left=BigInt(norm-4*d-2),eligible=left>0n&&left*left>BigInt(4*d-2)**2n*BigInt(p);
 R.push([p,norm,o,gg,d,eligible]);
 }return R;
}

const ff=n=>{let x=n,r=[];for(let p=2;p*p<=x;p++)if(x%p===0){let e=0;while(x%p===0){x/=p;e++;}r.push([p,e]);}if(x>1)r.push([x,1]);return r;};
const rows=clock(30000).map(([p,N,o,m,d])=>({p,N,o,b:o/(o%2===0?2:1),h:N/d/((N/d)%2===0?2:1)}));
rows.forEach(x=>x.f=ff(x.h));
function priv(A){let regs=new Map;for(const o of A)for(const[q,e] of o.f){if(!regs.has(q))regs.set(q,new Map);let m=regs.get(q);m.set(e,(m.get(e)||0)+1)}
return A.map(o=>{let hh=1;for(const[q,e]of o.f){let E=0;for(const[k,c]of regs.get(q))if(k!==e||c>1)E=Math.max(E,k);hh*=q**Math.max(0,e-E)}return {...o,hh}})}
function curve(o,zero){let D=o.N/o.hh,g=D%2?D:D-1,b=o.N===o.p-1&&!(D%2)?2:0,L=o.N-b-(zero?0:2*D);
return L>0&&BigInt(L)**2n>BigInt(2*g)**2n*BigInt(o.p);}
function exact(row,allowZero=false){const {p,b,hh}=row, step=b/hh;
 let sq=new Int8Array(p).fill(-1);sq[0]=0;for(let i=1;i<=(p-1)/2;i++)sq[i*i%p]=1;
 let u=1,v=1, t=[];for(let i=0;i<b;i++){t.push(v*v%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];}
 for(let e=0;e<step;e++){
  const w=[];for(let i=e;i<b;i+=step){const x=t[i];if(!w.includes(x))w.push(x)}
  for(let c=1;c<p;c++)if((6*c+5)%p){
   let bits=0;
   for(const a of w){
    let s=sq[(a+c)%p];bits|=s===1?1:s===-1?2:allowZero?3:0;if(bits===3)break;
   }
   if(bits!==3)return [false,e,c,bits,w.length];
  }
 }
 return [true];
}
function peel(rows,allowZero=false){
 let left=rows,rounds=[], audit=[];
 for(;;){
  let next=[], byCurve=[],byExact=[],wedges=[];
  for(const v of priv(left)){
   if(curve(v,false)){byCurve.push(v.p);continue;}
   let x=exact(v,allowZero);if(x[0])byExact.push([v.p,v.hh,v.b]);else{next.push(v);if(v.hh>3)wedges.push([v.p,v.hh,x]);}
  }
  rounds.push([byCurve,byExact,wedges]);
  if(next.length===left.length)return [rounds,next];
  left=next;
 }
}

for (const allowZero of [false,true]) {
 const [r,left]=peel(rows,allowZero);
 if(left.length!==2926 || r.length!==2 || r[0][0].length!==312 ||
    r[0][1].map(x=>x[0]).join()!=="8837,17957,21317,27847" ||
    r[1][0].length || r[1][1].length || ![8191,17443].every(p=>left.some(o=>o.p===p)))
   throw Error("peeling census");
 const miss=r[1][2];
 if(JSON.stringify(miss)!=='[[19207,7,[false,0,24,1,7]],[27437,19,[false,1,14974,2,19]]]')
   throw Error(JSON.stringify(miss));
}
~~~
