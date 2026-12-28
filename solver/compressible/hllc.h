// Allaire two-material equations. Shared C++/Metal, in SI units.
// Conserved slots: m1,m2,jx,jy,jz,E,alpha. Primitive slots: m1,m2,u,v,w,p,alpha.
// i[0..2] are packed strides, i[3] field length, i[4] direction, i[5] order,
// i[6] blend with original state, i[7] chunks per row, i[8] periodic bits.
// r[0..3] A1,A2,B1,B2, r[4..6] inverse widths, r[7] dt, r[8..10] areas.
#include "../base/kernel.h"
#define HS A.i[3]
#define HLOC(x,y,z) ((x)+2 + ((y)+(A.n[1]>1?2:0))*A.i[1] + ((z)+(A.n[2]>1?2:0))*A.i[2])
#define HCHUNK 32
#define HROWS 16

struct Flow7 { real v[7]; };
FN Flow7 load7(ARGS_REF A, PTR buffer, int c) {
  Flow7 w;
  for (int m=0;m<7;++m) w.v[m]=buffer[c+m*HS];
  return w;
}
FN real eos_a(ARGS_REF A, real a) {return a*A.r[0]+(real(1)-a)*A.r[1];}
FN real eos_b(ARGS_REF A, real a) {return a*A.r[2]+(real(1)-a)*A.r[3];}
FN real kinetic7(Flow7 w, real rho) {
  return real(.5)*rho*(w.v[2]*w.v[2]+w.v[3]*w.v[3]+w.v[4]*w.v[4]);
}
FN real pressure7(ARGS_REF A, Flow7 q) {
  real rho=q.v[0]+q.v[1], a=q.v[6];
  return (q.v[5]-eos_b(A,a)-kinetic7(q,real(1)/rho))/eos_a(A,a);
}
FN real sound_squared(ARGS_REF A, real rho, real p, real a) {
  real h=eos_a(A,a);
  return ((h+real(1))*p+eos_b(A,a))/(rho*h);
}

// Ghost mapping is built once. A negative entry encodes reflection of the
// normal component. Edges and corners outside two axes are never sampled.
KERNEL(shock_primitive)(ARGS, IN(Q,1), INI(map,2), OUT(P,3), POS) {
  int c=int(t.x)+int(t.y)*A.i[1]+int(t.z)*A.i[2], tag=map[c], source=tag<0?(-1-tag)/3:tag;
  Flow7 q=load7(A,Q,source);
  real rho=q.v[0]+q.v[1], p=pressure7(A,q);
  P[c]=q.v[0]; P[c+HS]=q.v[1];
  for (int d=0;d<3;++d) {
    real u=q.v[d+2]/rho;
    P[c+(2+d)*HS]=tag<0 && (-1-tag)%3==d ? -u : u;
  }
  P[c+5*HS]=p; P[c+6*HS]=q.v[6];
  P[c+7*HS]=sqrt(sound_squared(A,rho,p,q.v[6]));
}
FN real slope7(real left, real right) {
  // Generalized minmod, theta=1.5. Arithmetic sign comparisons avoid
  // multiplying two extreme differences just to test their signs.
  if ((left>real(0))!=(right>real(0))) return real(0);
  real cap=real(1.5)*fmin(fabs(left),fabs(right));
  return copysign(fmin(cap,fabs(real(.5)*(left+right))),left);
}
FN bool valid7(Flow7 w) {
  for (int i=0;i<7;++i) if (!isfinite(w.v[i])) return false;
  return w.v[0]>=real(0) && w.v[1]>=real(0) && w.v[0]+w.v[1]>real(0) &&
         w.v[6]>=real(0) && w.v[6]<=real(1);
}

// Flux arrays hold the six conservative fluxes, contact speed, upwind volume
// fraction, and a bound on acoustic speed. Negative bound rejects the stage.
KERNEL(shock_flux)(ARGS, IN(P,1), OUT(F,2), POS) {
  int c=HLOC(int(t.x),int(t.y),int(t.z)), d=A.i[4], step=A.i[d], n=2+d;
  Flow7 l=load7(A,P,c-step), r=load7(A,P,c);
  real speed=fmax(fabs(l.v[n])+P[c-step+7*HS],fabs(r.v[n])+P[c+7*HS]);
  if (A.i[5]==2) {
    Flow7 left=l, right=r;
    for (int m=0;m<7;++m) {
      real diff=r.v[m]-l.v[m];
      left.v[m]+=real(.5)*slope7(l.v[m]-P[c-2*step+m*HS],diff);
      right.v[m]-=real(.5)*slope7(diff,P[c+step+m*HS]-r.v[m]);
    }
    if (valid7(left) && sound_squared(A,left.v[0]+left.v[1],left.v[5],left.v[6])>real(0)) l=left;
    if (valid7(right) && sound_squared(A,right.v[0]+right.v[1],right.v[5],right.v[6])>real(0)) r=right;
  }
  real rl=l.v[0]+l.v[1], rr=r.v[0]+r.v[1], ul=l.v[n], ur=r.v[n];
  real pl=l.v[5], pr=r.v[5];
  real cl=sqrt(sound_squared(A,rl,pl,l.v[6])), cr=sqrt(sound_squared(A,rr,pr,r.v[6]));
  speed=fmax(speed,fmax(fabs(ul)+cl,fabs(ur)+cr));
  real um=real(.5)*(ul+ur), cm=real(.5)*(cl+cr);
  real sl=fmin(ul-cl,um-cm), sr=fmax(ur+cr,um+cm);
  real dl=rl*(sl-ul), dr=rr*(sr-ur);
  // Evaluate about the mean velocity. This keeps equal-velocity contacts
  // and antisymmetric normal velocities at a wall exact in either precision.
  real s=um+((pr-pl)+(ul-um)*dl-(ur-um)*dr)/(dl-dr);
  // For a very dilute downstream state the mean acoustic speed can
  // underestimate the contact. Widen the fan without increasing the
  // endpoint CFL estimate. An unordered second estimate rejects the step.
  if (!(sl<s && s<sr)) {
    sl=fmin(ul-cl,ur-cr); sr=fmax(ul+cl,ur+cr);
    dl=rl*(sl-ul); dr=rr*(sr-ur);
    s=um+((pr-pl)+(ul-um)*dl-(ur-um)*dr)/(dl-dr);
  }
  bool ok=sl<s && s<sr && dl<real(0) && dr>real(0) && isfinite(speed);
  bool fan=sl<real(0) && sr>real(0);
  bool use_left=sl>=real(0) || (fan && s>=real(0));
  Flow7 w=use_left?l:r;
  real rho=w.v[0]+w.v[1], p=w.v[5], u=w.v[n];
  real energy=kinetic7(w,rho)+eos_a(A,w.v[6])*p+eos_b(A,w.v[6]);
  real normal=u, fac=real(1);
  if (fan && ok) {
    real sk=use_left?sl:sr;
    fac=(sk-u)/(sk-s);
    energy=fac*(energy+(s-u)*(rho*s+p/(sk-u)));
    p+=(use_left?dl:dr)*(s-u);
    normal=s;
  }
  // Equivalent to F_K + S_K (U*_K - U_K), with no large nearly equal
  // fluxes subtracted to recover transport at a slowly moving contact.
  real mass_speed=normal*fac;
  F[c]=w.v[0]*mass_speed; F[c+HS]=w.v[1]*mass_speed;
  for (int e=2;e<5;++e)
    F[c+e*HS]=e==n ? rho*mass_speed*normal+p : rho*mass_speed*w.v[e];
  F[c+5*HS]=normal*(energy+p);
  F[c+6*HS]=s;
  F[c+7*HS]=s>=real(0)?l.v[6]:r.v[6];
  F[c+8*HS]=ok ? speed : real(-1);
}

FN bool state_test(ARGS_REF A,Flow7 w,REF(real) p,REF(real) c2) {
  if (!valid7(w)) return false;
  p=pressure7(A,w);
  c2=sound_squared(A,w.v[0]+w.v[1],p,w.v[6]);
  return isfinite(p) && isfinite(c2) && c2>real(0);
}

// H(W) first, then optional 1/2 W^n + 1/2 H(W). Test both states.
// Q and Base may alias. Output and diagnostics always have separate buffers.
KERNEL(shock_update)(ARGS, IN(Q,1), IN(Base,2), IN(fx,3), IN(fy,4), IN(fz,5), OUT(Y,6), OUT(test,7), POS) {
  int c=HLOC(int(t.x),int(t.y),int(t.z));
  Flow7 w=load7(A,Q,c);
  real a=w.v[6];
  for (int d=0;d<3;++d) if (A.n[d]>1) {
    PTR f=d==0?fx:d==1?fy:fz;
    int h=c+A.i[d]; real scale=A.r[7]*A.r[4+d];
    for (int m=0;m<6;++m) w.v[m]+=scale*(f[c+m*HS]-f[h+m*HS]);
    w.v[6]+=scale*(f[c+6*HS]*(f[c+7*HS]-a)-f[h+6*HS]*(f[h+7*HS]-a));
  }
  real p=real(-1),c2=real(-1);
  bool ok=state_test(A,w,p,c2);
  real lo=w.v[6], hi=lo, m1=w.v[0], m2=w.v[1];
  if (A.i[6]) {
    for (int m=0;m<7;++m) w.v[m]=real(.5)*(w.v[m]+Base[c+m*HS]);
    real p2=real(-1), c22=real(-1);
    ok=ok && state_test(A,w,p2,c22);
    p=fmin(p,p2); c2=fmin(c2,c22);
    lo=fmin(lo,w.v[6]); hi=fmax(hi,w.v[6]);
    m1=fmin(m1,w.v[0]); m2=fmin(m2,w.v[1]);
  }
  for (int m=0;m<7;++m) Y[c+m*HS]=w.v[m];
  test[c]=lo; test[c+HS]=hi;
  test[c+2*HS]=m1; test[c+3*HS]=m2;
  test[c+4*HS]=p; test[c+5*HS]=ok?c2:real(-1);
}

// Coalesce rows in chunks, leaving only small reductions to the host.
// Positive flux means entry through a low face. Periodic pairs cancel.
KERNEL(shock_report)(ARGS, IN(test,1), IN(fx,2), IN(fy,3), IN(fz,4), OUT(out,5), POS) {
  int i0=int(t.x)*HCHUNK, j=int(t.y), k=int(t.z);
  int pos=HROWS*(int(t.x)+A.i[7]*(j+A.n[1]*k));
  real totals[HROWS];
  for (int m=0;m<HROWS;++m) totals[m]=real(0);
  for (int i=i0;i<i0+HCHUNK && i<A.n[0];++i) {
    int c=HLOC(i,j,k);
    for (int m=0;m<6;++m) {
      real v=test[c+m*HS];
      totals[m]=i==i0?v:m==1?fmax(v,totals[m]):fmin(v,totals[m]);
    }
    for (int d=0;d<3;++d) if (A.n[d]>1) {
      PTR f=d==0?fx:d==1?fy:fz;
      int ix=d==0?i:d==1?j:k, h=c+A.i[d];
      real sl=f[c+8*HS], sr=f[h+8*HS];
      if (!(sl>real(0) && sr>real(0))) totals[15]=real(1);
      totals[6+d]=fmax(totals[6+d],fmax(sl,sr));
      if ((A.i[8] & (1<<d))!=0 || (ix!=0 && ix!=A.n[d]-1)) continue;
      int b=ix==0?c:h;
      real sign_area=ix==0?A.r[8+d]:-A.r[8+d];
      for (int m=0;m<6;++m) totals[9+m]+=sign_area*f[b+m*HS];
    }
  }
  for (int m=0;m<HROWS;++m) out[pos+m]=totals[m];
}
