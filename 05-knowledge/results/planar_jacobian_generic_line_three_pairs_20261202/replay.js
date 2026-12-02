'use strict';
// Exact coefficient checks for the cubic obstruction. No dependencies.
function ok(x, label) { if (!x) throw Error(label); }
function add(a,b) {
  return Array.from({length:Math.max(a.length,b.length)}, (_,i)=>(a[i]||0n)+(b[i]||0n));
}
function mul(a,b) {
  const c=Array(a.length+b.length-1).fill(0n);
  for(let i=0;i<a.length;i++) for(let j=0;j<b.length;j++) c[i+j]+=a[i]*b[j];
  return c;
}
function sc(c,a) {return a.map(x=>c*x);}
function eq(a,b) {
  return add(a,sc(-1n,b)).every(x=>x===0n);
}
const w=[0n,1n], d=[-1n,1n], Lp=[-1n,3n];
// M = -10w/(3d), K=(3wd+8w)/(3d). Verify the midpoint ODE with denominator 3d.
const lhs=add(sc(20n,w),sc(10n,mul(Lp,w)));
const rhs=add(mul(Lp,add(sc(3n,mul(w,d)),sc(8n,w))),
              add(sc(-9n,mul(w,mul(d,d))),sc(24n,w)));
ok(eq(lhs,rhs),'midpoint ODE');
ok(eq(add(mul(mul(d,d),d),sc(-1n,Lp)),[0n,0n,-3n,1n]),'monomial minus linear part');
// Multiply the cubic comparison by 9 and read independent coefficient columns.
const A=mul([6n],[-5n,-6n,3n]);
const C=mul([0n,-6n],[-5n,-6n,3n]);
const E=mul([0n,-20n],[-5n,3n]);
const t=[27n,-9n,0n,0n];
const rows=Array.from({length:4},(_,i)=>[A[i]||0n,C[i]||0n,E[i]||0n,t[i]]);
const weights=[-3n,15n,25n,75n];
const combination=rows[0].map((_,i)=>rows.reduce((s,r,j)=>s+weights[j]*r[i],0n));
ok(eq(combination,[0n,0n,0n,-216n]),'constant certificate');
console.log('Cubic midpoint, monomial comparison, and exact inconsistency checked.');
