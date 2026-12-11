# The dyadic congruence cover has a rank-one mixed kernel

This is the dyadic companion to Kaczynski's three-threshold congruence cover calculation at odd primes. In rank one there is an extra coupling between the scalar and upper shear, which changes the minimum regular degree. In every higher symplectic rank the coupling disappears: off-diagonal symmetric tests detect it.

Let K be the level-a principal congruence group in Sp_(2r)(Z/2^e), with 1≤a<e. Mark the free Lagrangians lifting the standard horizontal summand mod 2^a. Put n=e−a and d=r(r+1)/2. The space consists of the graphs 2^a Z for symmetric Z mod 2^n. Lower shears act transitively, so the least degree is 2^(nd). Write ρ(m,a) for the number of units u mod 2^m with u≡1 mod 2^a and u²≡1 mod 2^m; it is 1 when m≤a. The ordinary scalar-root list gives ρ(2,1)=2, ρ(m,1)=4 for m≥3, and ρ(m,a)=2 for m>a≥2.

The exact least **regular** degree is
```
2^[nd + (n−a)_+ r² + (n−2a)_+ d] / ρ(n,a)   (r≥2, or n≤2a),
2^[3(n−a)−1] / ρ(n−1,a)                      (r=1, n>2a).
```

## Kernel calculation

The stabilizer of the zero graph is upper block triangular. Its members are unique products of diag(A,A^(−t)) and the upper symmetric shear T, with A≡I, T≡0 mod 2^a. To fix all graphs they must satisfy, mod 2^n,
`Z = A^t Z A + 2^a (A^t Z A) T Z`
for every symmetric Z. The total size of K is 2^[n(r²+2d)] by the corresponding lower/diagonal/upper factorization: each block varies independently in its congruence class.

When n≤2a the quadratic term vanishes. Taking Z=I gives A^t A=I, and then A commutes with all symmetric matrices, so it is scalar at precision n and its square is one. (Commutation with the diagonal projectors makes it diagonal; the off-diagonal symmetric matrix units identify all diagonal entries.)

When n>2a, taking Z and −Z separately gives A^t ZA=Z mod 2^(n−1); taking Z=I in the quadratic condition also gives 2^a T=0 mod 2^(n−1). Thus A=uI+2^(n−1)M and 2^a T=2^(n−1)N mod 2^n, with N symmetric. The remaining condition over F₂ is
`c Z + M^t Z + ZM + ZNZ = 0,   c=(u²−1)/2^(n−1) mod 2.`
Take Z=E_ii: M is diagonal and N_ii=c. Taking Z=E_ii+E_jj gives N_ij=0. If r≥2, take Z=E_ij+E_ji: its square has diagonal entries one in positions i and j, which forces c=0, after which M is scalar. So the two dyadic precisions really do separate in higher rank. In that case the kernel consists of A scalar mod 2^n with square one and T=0 mod 2^(n−a); counting these independent cuts gives the first formula.

For r=1 the last off-diagonal test is unavailable. The conditions are exactly 2^(a+1)T=0 and 1−u²=2^a u²T mod 2^n. Necessity follows from Z=±1; sufficiency uses that z²−z is even for every integer z. Thus choose any u with u²=1 mod 2^(n−1), and T has one forced residue mod 2^(n−a), not necessarily zero. There are 2^(a+1)ρ(n−1,a) choices for u mod 2^e and 2^(2a) choices for T, giving the second formula.

For a=1,e=5,r=1, the marked repair takes 16 sheets and the regular repair 64. The kernel includes u=3,T=4: neither block meets the separate precision-n tests, yet their effects cancel on every graph. Merely inserting the dyadic scalar-root count into the odd-prime formula would give 128 instead of 64. The higher-rank marks restore the distinction by testing off-diagonal graphs. This is a local finite model of extra data needed for polarization, not a global gluing construction.

## Exact replay

The replay exhausts the projected upper factors and graph tests in 32 rank-one cases, and in three rank-two cases, including the first active quadratic threshold.

```js
console.log((function(){
const mod=(x,q)=>(x%q+q)%q;
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
const trans=([a,b,c,d])=>[a,c,b,d];
function tuples(q,step,k,visit,T=[]){
 if(!k){visit(T);return;}
 for(let x=0;x<q;x+=step)tuples(q,step,k-1,visit,[...T,x]);
}
const cases=[];
for(let a=1;a<=4;a++)for(let n=1;n<=8;n++){
 const q=2**n,D=2**a;let seen=0;
 for(let u=1;u<=q;u+=D)for(let T=0;T<q;T+=D){
  const analytic=n<=2*a?mod(u*u-1,q)===0:
   mod(1-u*u-u*u*D*T,q)===0&&mod(2*D*T,q)===0;
  let brute=true;
  for(let z=0;z<q;z++)if(mod(z-u*u*z-u*u*D*T*z*z,q)!==0){brute=false;break;}
  if(brute!==analytic)throw Error(JSON.stringify({a,n,u,T}));
  seen+=brute;
 }
 cases.push([a,n,seen]);
}
const rankTwo=[];
for(const [a,n] of [[1,2],[1,3],[2,3]]){
 const q=2**n,D=2**a, zs=[];let seen=0;
 tuples(q,1,3,([i,j,k])=>zs.push([i,j,j,k]));
 tuples(q,D,4,([i,j,k,l])=>{
  const A=[i+1,j,k,l+1];
  tuples(q,D,3,([x,y,z])=>{
   const T=[x,y,y,z];
   const pred=j===0&&k===0&&i===l&&mod((i+1)**2-1,q)===0&&T.every(v=>mod(D*v,q)===0);
   const brute=zs.every(Z=>{
    const U=mul(mul(trans(A),Z),A),V=mul(mul(U,T),Z);
    return Z.every((w,m)=>mod(w-U[m]-D*V[m],q)===0);
   });
   if(brute!==pred)throw Error(JSON.stringify({a,n,A,T}));
   seen+=brute;
  });
 });
 rankTwo.push([a,n,seen]);
}
return {rankOneCases:cases.length,rankTwo,example:cases.find(x=>x[0]===1&&x[1]===4)};
})());
```
