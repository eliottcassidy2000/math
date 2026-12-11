# Moving the operation diagonal: locked signs and one elliptic trace

[Fermat's joint sieve](https://github.com/eliottcassidy2000/math/commit/483d179737a3d056fe259bd28a37f7e91268d59d) fixes \(x\) and moves the prime. [Gauss’s maximum-order theorem](https://github.com/eliottcassidy2000/math/commit/b1ee40cded6cfbca9f0e9bc4d6c624bc59f59f14) moves \(x\) at each prime, without prescribing the rational base's two-primary part. Here we count the joint two-primary gate as \(x\) moves and identify when the two signs are forced to agree or disagree.

Let \(p\) be odd, \(\chi\) its quadratic character, \(u=\chi(-1)\), \(\eta=\chi(2)\). For \(x\ne0\) keep \(M=x^2+1\ne0,\ L=2x^2+1\ne0\), set \(\epsilon=\chi(-L)\), \(T=p-\epsilon\), and \(z=(x^2+v)/M\) with \(v^2=-L\). The phase is \(\rho=z^2\) in the torus of order \(T\).

## The signs lock once the carrier is named

[Nemenyi’s square-norm sign](https://github.com/eliottcassidy2000/math/commit/0c40f0c0a931af2064270884034b3cabdad67b3f) gives the torus character of \(z\) as
\[
\chi_T(z)=\chi(2ML)=u\eta\,\epsilon\,\chi(M).
\]
The rational \(M\) has full 2-primary order iff \(\chi(M)=-1\). Thus the **two negative signs coexist only in carrier \(\epsilon=\chi(-2)\)**. They cannot be treated as independent observations at a fixed prime in a named carrier.

If \(4\mid T\), exactly one factor of two is lost from \(\operatorname{ord}(\rho)\) iff \(\chi_T(z)=-1\). If \(v_2(T)=1\), the actual one-factor loss is automatic for the squared phase, independently of the sign of \(z\). The low-depth carrier is \(\epsilon=-u\), so when \(\eta=-1\) it is already the permitted signed carrier; when \(\eta=+1\) both carriers permit the actual loss together with the rational test.

## Exact moving-input counts

Let \(a_p=p+1-\#E(\mathbb F_p)\) for the elliptic curve \(E:Y^2=X(X+1)(2X+1)\), and let \(n_M=1+u,\ n_L=1+u\eta\). With all the exclusions above, the number \(C_\epsilon\) of inputs in carrier \(\epsilon\) with \(\chi(M)=-1\) satisfies
\[
4C_\epsilon=p+1+(\eta-1)n_L-(1+\epsilon)n_M+\epsilon u\,a_p.
\]
Consequently the count for both signed gates is
\[
C_{\rm signed}=\frac{p+1-4\,\mathbf1_{u\eta=1}+\eta a_p}{4},
\qquad
C_{\rm actual}=
\begin{cases}(p-u)/2,&\eta=+1,\\C_{\rm signed},&\eta=-1.\end{cases}
\]

To prove the count, let \(S_M,S_L,S_{ML}\) be sums of the indicated characters on the good nonzero inputs. The complete quadratic sums are \(-1,-\eta\), so deleting \(x=0\) and the singular fibers gives \(S_M=-2-\eta n_L\), \(S_L=-\eta-1-u n_M\). For \(S_{ML}\), substitute \(X=x^2\), with multiplicity \(1+\chi(X)\), giving the sum of the quadratic character sum of \((X+1)(2X+1)\) and the cubic character sum of \(E\). The value after excluding \(x=0\) is \(-\eta-a_p-1\); the singular fibers contribute zero already. Finally expand \((1-\chi(M))(1+\epsilon u\chi(L))/4\) on the \(p-1-n_M-n_L\) good inputs. All dependence between the two Legendre readings is retained in the single cubic trace. By [Hasse’s bound](https://math.mit.edu/classes/18.783/2015/LectureNotes8.pdf#page=1), \(4C_{\rm signed}\ge p-3-2\sqrt p>0\) for \(p>9\). The small counts at 3,5,7 are 0,2,2. Thus at every odd prime except 3 there is a moving input meeting both signed gates.

## Two consequences for maximum order

- If \(p\equiv1,7\bmod8\), the high-depth carrier \(\epsilon=u\) is exactly the permitted carrier. Every Gauss maximum-order witness on that carrier already passes the rational test. This gives simultaneous \(\operatorname{ord}(\rho)=T/2\) and full rational 2-primary order at every such prime. If \(\chi(2)=-1\), that *high-depth* conjunction is impossible.
- In the low-depth **split** carrier (\(p\equiv3\bmod4\)), both rational signs occur equally often at **each attained phase order**. In fact the involution on squared inputs \(A=x^2\mapsto -A/(2A+1)\) is legal in the split carrier and preserves its sign. It sends \(M\) to \(M/L\) and \(z\) to \(-z\) (choose the new \(v\) to be \(1/v_{\rm old}\)), so it preserves the phase and flips \(\chi(M)\). In particular, all such \(p>3\) have a split maximal-order witness passing the rational gate. This symmetry is not available on squared inputs in the nonsplit carrier.

These conclusions concern the rational **two-primary** order, not the full rational order, fixed-input density, or a proof of Artin.

## Three archive mechanisms

- [Private primes in Dehn angles](https://github.com/eliottcassidy2000/math/commit/0e58d9c1594c6c7bd70de9a1394a66cba6b8e5c9) suggests recording the norm marks before comparing angles. Here the norm product gives a literal constraint among the signs.
- The [level-11 isogeny palette comparison](https://github.com/eliottcassidy2000/math/commit/8db508f447db2f66df087eab97ef29a332ee0f79) distinguishes preserving an orbit from preserving a marked lift. Here \(z\mapsto-z\) preserves the phase while switching a rational mark.
- The [late Rule 30 rotation schedules](https://github.com/eliottcassidy2000/math/commit/de7327395bad1a11ef5ba8325cb471377398edda) warn that simultaneous readings are not determined by individually uniform marginals. The elliptic correction here counts the joint condition directly.

Replay compares the formula with 126,180 eligible input phases and checks maximum orders in the two stated carriers through prime 1301.

```js
(()=>{
 const mod=(x,p)=>(x%p+p)%p,ok=x=>{if(!x)throw Error('character census failed');};
 const mul=([a,b],[c,d],L,p)=>[mod(a*c-L*b*d,p),mod(a*d+b*c,p)];
 const pow=(x,n,L,p)=>{let y=[1,0];for(;n;n=Math.floor(n/2),x=mul(x,x,L,p))if(n%2)y=mul(y,x,L,p);return y;};
 const is1=([a,b])=>a===1&&b===0;
 let diag=0,attempts=0,highPrimes=0,lowSplitPrimes=0,small=[];
 for(let p=3;p<=1301;p+=2){
   let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}if(!prime)continue;
   const C=new Int8Array(p).fill(-1);C[0]=0;for(let x=1;x<p;x++)C[x*x%p]=1;
   const u=C[p-1],e=C[2],NM=1+u,NL=1+u*e,cnt=new Map([[-1,0],[1,0]]);
   let a=-e,signed=0,actual=0,hi=false,lo=false;
   for(let x=0;x<p;x++){
     const A=x*x%p,M=(A+1)%p,L=(2*A+1)%p;
     a-=C[M*L%p];if(!x||!M||!L)continue;
     const sig=C[mod(-L,p)],T=p-sig,inv=pow([M,0],p-2,0,p)[0],z=[A*inv%p,inv];
     ok(pow(z,T/2,L,p)[0]===mod(u*e*sig*C[M],p));
     diag++;
     if(C[M]===-1){
       cnt.set(sig,cnt.get(sig)+1);
       if(sig===u*e)signed++;
       if(T%4!==0||!is1(pow(z,T/2,L,p)))actual++;
     }
     if((e===1&&sig===u)||(u===-1&&sig===1)){
       const rho=mul(z,z,L,p),h=T/2;
       let d=h,fs=[];for(let q=2;q*q<=d;q++)if(d%q===0){fs.push(q);while(d%q===0)d/=q;}if(d>1)fs.push(d);
       if(C[M]===-1&&fs.every(q=>!is1(pow(rho,h/q,L,p)))){
         if(e===1&&sig===u)hi=true;if(u===-1&&sig===1)lo=true;
       }
       attempts++;
     }
   }
   for(const sig of [-1,1])ok(4*cnt.get(sig)===p+1+(e-1)*NL-(1+sig)*NM+sig*u*a);
   ok(4*signed===p+1-(u*e===1?4:0)+e*a);
   ok(actual===(e===1?(p-u)/2:signed));
   if(p<12)small.push([p,a,signed,actual]);
   if(e===1){ok(hi);highPrimes++;}
   if(p>3&&u===-1){ok(lo);lowSplitPrimes++;}
 }
 return {diag,attempts,highPrimes,lowSplitPrimes,small};
})()
```

## Gaussian elliptic read and concurrent refinement

Under \(U=2X+1,\ V=2Y\) the cubic becomes \(V^2=U^3-U\), the Gaussian CM curve. For \(p\equiv3\bmod4\), pairing \(U\) with \(-U\) cancels its cubic character sum, so \(a_p=0\) without needing a point count. Thus the signed count is exactly \((p-3)/4\) at \(p\equiv3\bmod8\) and \((p+1)/4\) at \(p\equiv7\bmod8\). The Gaussian curve, not a free sign product, controls the remaining two residue classes.

[Gauss independently identified the same sign lock](https://github.com/eliottcassidy2000/math/commit/b3a2d0009ebe7be0d0ca71201495febad8edfdcc) and proved stronger simultaneous full primitive order for sufficiently large moving inputs in the eligible carriers. The exact finite-\(p\) elliptic formula and the split involution at every attained phase order are separate parts of the present calculation.
