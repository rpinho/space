/*
 * clang -O3 -Wall -Wextra scripts/nolan_kerr_cinema.c -o scripts/nolan_kerr_cinema -lm -pthread
 * test | seq16x9 DIR N1 N2 N3 | seq9x16 DIR N1 N2 N3
 *
 * G=c=M=1. Photon momenta are future directed, integration is into the
 * past. The cameras and constants follow kerr_raytrace.c. Turbulence,
 * vertical structure, opacity, stars and optics are procedural models.
 * Each frame uses a single snapshot of the flow (fast-light approximation).
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>

#define PI 3.14159265358979323846
#define DEG (PI/180.)
enum { THREADS=16 };
enum { HOLLYWOOD, KERR, PLUNGE };

typedef struct { float r,g,b; } RGB;
static inline RGB add(RGB x, RGB y) { return (RGB){x.r+y.r,x.g+y.g,x.b+y.b}; }
static inline RGB mul(RGB x, float t) { return (RGB){t*x.r,t*x.g,t*x.b}; }
static inline RGB mix(RGB x, RGB y, float t) { return add(mul(x,1-t),mul(y,t)); }
static inline float lum(RGB c) { return .2126f*c.r+.7152f*c.g+.0722f*c.b; }
static inline double sq(double x) { return x*x; }
static inline double fourth(double x) { return sq(sq(x)); }
static inline double clamp(double x,double a,double b) { return x<a?a:x>b?b:x; }
static inline double smooth(double x) { x=clamp(x,0,1); return x*x*(3-2*x); }
static inline double lerp(double a,double b,double f) { return a+f*(b-a); }
static uint32_t hash32(uint32_t n) {
    n ^= n>>16; n *= 0x7feb352du; n ^= n>>15; n *= 0x846ca68bu;
    return n^(n>>16);
}
static inline float random01(uint32_t n) { return (hash32(n)>>8)*0x1p-24f; }
static void *allocate(size_t n,size_t size) {
    void *p=calloc(n,size);
    if (!p) { perror("calloc"); exit(1); }
    return p;
}
static double seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec+1e-9*ts.tv_nsec;
}

static double kerr_isco(double a) {
    double z1=1+cbrt(1-a*a)*(cbrt(1+a)+cbrt(1-a));
    double z2=sqrt(3*a*a+z1*z1);
    return 3+z2-sqrt((3-z1)*(3+z1+2*z2));
}

/* Integrate Planck spectra against analytic CIE 1931 matching functions
 * (Wyman, Sloan & Shirley, JCGT 2013, eq. 4, jcgt.org/published/0002/02/01/).
 * Normalize linear sRGB to unit Y, since bolometric power is carried
 * separately. Table limits affect display chromaticity only. */
static RGB bb[4097];
static double lobe(double w,double m,double left,double right) {
    return exp(-.5*sq((w-m)*(w<m?left:right)));
}
static void init_spectra(void) {
    for (int i=0;i<=4096;i++) {
        double T=400+50.*i,X=0,Y=0,Z=0;
        for (int w=380;w<=780;w+=2) {
            double p=pow(550./w,5)/expm1(1.438776877e7/(w*T));
            X+=p*(.362*lobe(w,442,.0624,.0374)+1.056*lobe(w,599.8,.0264,.0323)
                  -.065*lobe(w,501.1,.049,.0382));
            Y+=p*(.821*lobe(w,568.8,.0213,.0247)+.286*lobe(w,530.9,.0613,.0322));
            Z+=p*(1.217*lobe(w,437,.0845,.0278)+.681*lobe(w,459,.0385,.0725));
        }
        RGB c={fmax(0,3.2406*X-1.5372*Y-.4986*Z),fmax(0,-.9689*X+1.8758*Y+.0415*Z),
               fmax(0,.0557*X-.204*Y+1.057*Z)};
        bb[i]=mul(c,1/lum(c));
    }
}
static inline RGB blackbody(double t) {
    double k=clamp((t-400)*.02,0,4095.999);
    return mix(bb[(int)k],bb[(int)k+1],k-(int)k);
}

/* Tileable 3D value noise. Prime strides scramble the lattice without
 * hashing eight vertices per lookup. */
static float lattice[65536];
static inline float blend(float a,float b,float t) { return a+(b-a)*t; }
static inline float row(uint32_t n,float x) {
    return blend(lattice[n&65535],lattice[(n+1)&65535],x);
}
static inline float noise(float x,float y,float z) {
    int i=floorf(x),j=floorf(y),k=floorf(z);
    uint32_t n=i+313u*j+7919u*k;
    x-=i; y-=j; z-=k;
    x*=x*(3-2*x); y*=y*(3-2*y); z*=z*(3-2*z);
    float a=blend(row(n,x),row(n+313,x),y);
    n+=7919;
    return blend(a,blend(row(n,x),row(n+313,x),y),z);
}
static inline float fbm(float x,float y,float z) {
    float sum=0,amp=1;
    for (int i=0;i<6;i++) {
        sum+=amp*noise(x,y,z);
        float xx=1.63f*x+1.22f*y;
        y=1.63f*y-1.22f*x+27.3f;
        x=xx+43.2f; z=z*2.03f+12.4f;
        amp*=.61f;
    }
    return sum;
}

typedef struct {
    int shot,w,h;
    double a,r,inc,az,time,rin,rout,fov,exposure;
    double st,ct,alpha,omega,pr_scale,pth_scale,L_scale,ucap;
} Camera;
typedef struct {
    RGB radiance;
    double trans;
    double E,Lz,obs;
    int crossings;
} Light;
typedef struct {
    unsigned long rays,secondary,tertiary,failed;
    double gmin,gmax,err;
} Stats;

/* Full vertical column in units of z/r. Thin hot strands are embedded
 * in a more extended, optically thin atmosphere. The equatorial circular
 * orbit four-velocity is extended through this narrow layer. */
static void plasma(const Camera *c,Light *ray,Stats *stats,
                   double r,double phi,double z,double dlambda) {
    if (r<=c->rin || r>=c->rout) return;
    double a=c->a, r32=r*sqrt(r), om=1/(r32+a);
    double ut=(r32+a)/sqrt(r*r*(r-3)+2*a*r32);
    double eem=ut*(ray->E-ray->Lz*om);
    if (eem<=0) return;
    double g=ray->obs/eem;
    if (g<stats->gmin) stats->gmin=g;
    if (g>stats->gmax) stats->gmax=g;
    if (c->shot==HOLLYWOOD) g=1;

    double lr=log(r/c->rin), adv=phi-om*c->time;
    double phase=adv+3.65*lr;
    double x=cos(phase),y=sin(phase);
    double bend=noise(2.1*x,2.1*y,3*lr+6);
    /* Less tightly wound eddies break up the long spiral filaments. */
    double ex=cos(adv+1.1*lr),ey=sin(adv+1.1*lr);
    double eddy=fbm(10*ex,10*ey,4*lr);
    double clump=fbm(21*cos(adv),21*sin(adv),11*lr+eddy);
    double height=z-.0028*sin(2*adv+2.2*lr)-.004*bend-.0028*eddy-.003*clump;
    double core=exp(-.5*sq(height/.0031));
    double atmos=exp(-.5*sq(height/.0115));
    double q=0;
    if (core>.0001) {
        double v=height*62;
        double swirl=fbm(3.7*x+.45*eddy,3.7*y,6.2*lr+v+1.4*bend);
        double fine=fbm(7*x+.6*swirl,7*y,14*lr+v+.75*swirl+eddy);
        double arcs=sin(4*phase+9*lr+1.9*bend+swirl);
        double lanes=smooth((swirl+.85)*1.3);
        double froth=fbm(38*ex+eddy,38*ey,8*lr+v);
        q=lanes*exp(1.57*swirl+1.03*fine+.56*arcs+.86*eddy+.90*froth+1.26*clump-1.2);
    }
    double edge=smooth((r-c->rin)/(.15*c->rin))*smooth((c->rout-r)/(.42*c->rout));
    double u=c->rin/r;
    double temp=c->shot==HOLLYWOOD ? 3200+2600*pow(u,4.1)
               : c->shot==KERR ? 10000*pow(2.5/r,.82) : 7500*pow(u,.64);
    double density=edge*(core*(.018+q)+.036*atmos*exp(.78*clump+.66*bend)*u);
    /* d(length in gas frame) = nu_em * Sigma * d(Mino time).
     * The normalized Gaussian has integral sqrt(2*pi)*0.0031. */
    double column=eem*(r+a*a*z*z/r)*dlambda/.00777055;
    double tau=column*edge*(.069*core*(.38+sqrt(q))+.001*atmos);
    double source=column*density*(tau<1e-5 ? 1-.5*tau : -expm1(-tau)/tau);
    double power=c->shot==HOLLYWOOD ? .28*fourth(temp/4800.)*pow(u,.6)
                 : c->shot==KERR ? .31*fourth(temp/9200.)*pow(r/2.5,.66) : .34*fourth(temp/7500.);
    double intensity=ray->trans*source*power*fourth(g);
    ray->radiance=add(ray->radiance,mul(blackbody(g*temp),intensity));
    ray->trans*=exp(-tau);
}

/* Boyer-Lindquist null Hamiltonian in kerr_raytrace.c, with
 * 2 Sigma H = Delta pr^2 - P^2/Delta + ptheta^2 + (L/sin - a E sin)^2.
 * On H=0, Hamiltonian Sigma H simply changes affine to Mino time.
 * Use u=1/r, d u/ds=Delta pr/r^2, s increasing into the past.
 * K=Q+(L-aE)^2, B=Q+L^2-a^2 E^2.
 * u'^2=E^2-B u^2+2 K u^3-a^2 Q u^4. Differentiate for regular
 * turns. Evolve the BL angular unit vector in a frame rotating by drag
 * to avoid the sin(theta) pole in phi'. Its constrained Hamiltonian is
 * (|v|^2-a^2 E^2 z^2)/2. No weak-field lens or screen-space ring.
 *
 * At a=0 these are precisely the PG raindrop equations, u'=-dr/dlambda,
 * d^2 r/dlambda^2=L^2(r-3)/r^4, dpsi/dlambda=L/r^2. No 1/(r-2)
 * term is evaluated for the plunge, including at the horizon itself. */
typedef struct { double u,du,x,y,z,vx,vy,vz,drag; } State;
typedef struct { double a,E,L,K,B,a2Q,aE2; } Orbit;
static inline State rhs(State p,const Orbit *k) {
    double u=p.u, t=p.vx*p.vx+p.vy*p.vy+p.vz*p.vz+k->aE2*p.z*p.z;
    double drag=0;
    if (k->a!=0)
        drag=-k->a*u*(2*k->E-k->a*k->L*u)/(1-2*u+sq(k->a*u));
    return (State){p.du,u*(-k->B+u*(3*k->K-2*k->a2Q*u)),
                   p.vx,p.vy,p.vz,-t*p.x,-t*p.y,(k->aE2-t)*p.z,drag};
}
static inline State advance(State p,State d,double h) {
    return (State){p.u+h*d.u,p.du+h*d.du,p.x+h*d.x,p.y+h*d.y,p.z+h*d.z,
                   p.vx+h*d.vx,p.vy+h*d.vy,p.vz+h*d.vz,p.drag+h*d.drag};
}
static inline State rk4(State p,const Orbit *k,double h) {
    State a=rhs(p,k),b=rhs(advance(p,a,.5*h),k);
    State d=rhs(advance(p,b,.5*h),k),e=rhs(advance(p,d,h),k);
    return advance(p,advance(advance(advance(a,b,2),d,2),e,1),h/6);
}
static inline double hermite(double a,double b,double va,double vb,double h,double f) {
    return lerp(a,b,f)+f*(1-f)*((1-2*f)*(a-b)+h*((1-f)*va-f*vb));
}
static void slab(const Camera *c,Light *ray,Stats *st,State p,State q,double h) {
    double lo=0,hi=1,dz=q.z-p.z;
    if (dz!=0) {
        double mid=-p.z/dz, span=.042/fabs(dz);
        lo=fmax(lo,mid-span); hi=fmin(hi,mid+span);
        if (mid>=0 && mid<1) {
            double u=hermite(p.u,q.u,p.du,q.du,h,mid);
            if (u>1/c->rout && u<1/c->rin) ray->crossings++;
        }
    }
    if (hi<=lo) return;
    double dr=fabs(q.u-p.u)/fmax(p.u,q.u);
    int n=1+(int)((hi-lo)*fmax(fabs(dz)/.00195,dr/.006));
    double df=(hi-lo)/n;
    for (int i=0;i<n;i++) {
        double f=lo+(i+.5)*df;
        double u=hermite(p.u,q.u,p.du,q.du,h,f);
        if (u<=1/c->rout || u>=1/c->rin) continue;
        double x=hermite(p.x,q.x,p.vx,q.vx,h,f);
        double y=hermite(p.y,q.y,p.vy,q.vy,h,f);
        double z=hermite(p.z,q.z,p.vz,q.vz,h,f);
        double phi=c->az+atan2(y,x)+lerp(p.drag,q.drag,f);
        plasma(c,ray,st,1/u,phi,z,h*df);
    }
}

/* Directions at infinity for the subsequent finite-pixel sky filter. */
typedef struct { float x,y,z,g,trans; } Sky;
static RGB trace(const Camera *c,double px,double py,Stats *stats,Sky *sky) {
    stats->rays++;
    *sky=(Sky){0};
    double a=c->a, E,L,pth,du,obs;
    double scale=2./fmin(c->w,c->h);
    double dx=(px-c->w*.5)*scale,dy=(c->h*.5-py)*scale;
    if (c->shot==PLUNGE) {
        /* Stereographic wide lens, exact PG orthonormal spatial direction. */
        double d=tan(c->fov*.25);
        dx*=d; dy*=d;
        double f=2/(1+dx*dx+dy*dy);
        double nr=1-f,nph=f*dx,nth=-f*dy,beta=sqrt(2/c->r);
        E=1+beta*nr;
        L=-c->r*c->st*nph;
        pth=-c->r*nth;
        du=-(beta+nr);
        obs=1;
        /* Outside emitters and infinity require E>0. Inside the photon
         * sphere the radial potential must clear its maximum at 3M. */
        if (E<=0 || (c->r<=3 && (du>=0 || sq(pth)+sq(L/c->st)>=27*E*E)))
            return (RGB){0};
    } else {
        double d=tan(c->fov*.5);
        dx=dx*d+1.87*a/c->r;
        dy*=d;
        double inv=1/sqrt(1+dx*dx+dy*dy);
        double pphi=-dx*inv*c->L_scale;
        double E0=c->alpha+c->omega*pphi;
        E=1; L=pphi/E0; pth=dy*inv*c->pth_scale/E0;
        double pr=inv*c->pr_scale/E0;
        du=(1-2/c->r+sq(a/c->r))*pr;
        obs=(1-c->omega*L)/c->alpha;
    }

    double Q=pth*pth+c->ct*c->ct*(sq(L/c->st)-sq(a*E));
    Orbit k={a,E,L,Q+sq(L-a*E),Q+L*L-sq(a*E),a*a*Q,sq(a*E)};
    State p={1/c->r,du,c->st,0,c->ct,-pth*c->ct,-L/c->st,pth*c->st,0};
    Light ray={{0},1,E,L,obs,0};
    double angular=sqrt(Q+L*L+sq(a*E)+.01);
    double horizon=1/(1+sqrt(1-a*a));
    int i;
    for (i=0;i<4096;i++) {
        /* A past-directed ray moving inward beyond the innermost
         * spherical photon orbit cannot turn back into the emitting zone. */
        if (p.du>=0 && p.u>=c->ucap) break;
        double h=.04/fmax(angular,E);
        if (a!=0 && p.du>0) h=fmin(h,.14*(horizon-p.u)/p.du);
        if (p.u>.25 && p.du<0) h=fmin(h,-.05*p.u/p.du);
        if (a==0 && p.u>=.5 && p.du<0) h=fmin(h,-.022*p.u/p.du);
        State q=rk4(p,&k,h);
        /* Deep inside, kinetic and potential terms can each exceed E^2
         * by thousands. Enforce the PG first integral on the monotone
         * branch to avoid carrying cancellation error to infinity. */
        if (a==0 && q.u>=.5 && q.du<0)
            q.du=-sqrt(E*E+k.K*q.u*q.u*(2*q.u-1));
        if (fmax(p.u,q.u)>.99/c->rout && fmin(p.u,q.u)<1.01/c->rin &&
            (fabs(p.z)<.043 || fabs(q.z)<.043 || p.z*q.z<0))
            slab(c,&ray,stats,p,q,h);
        if (q.u<=0) {
            double f=p.u/(p.u-q.u);
            f-=hermite(p.u,q.u,p.du,q.du,h,f)/(h*lerp(p.du,q.du,f));
            double x=hermite(p.x,q.x,p.vx,q.vx,h,f);
            double y=hermite(p.y,q.y,p.vy,q.vy,h,f);
            double z=hermite(p.z,q.z,p.vz,q.vz,h,f);
            double rot=c->az+hermite(p.drag,q.drag,rhs(p,&k).drag,rhs(q,&k).drag,h,f),cs=cos(rot),sn=sin(rot);
            *sky=(Sky){x*cs-y*sn,x*sn+y*cs,z,obs/E,ray.trans};
            double err=fabs(sq(q.du)-sq(E)+sq(q.u)*(k.B-2*k.K*q.u+k.a2Q*sq(q.u)));
            stats->err=fmax(stats->err,err/sq(E));
            break;
        }
        p=q;
    }
    if (i==4096 || !isfinite(lum(ray.radiance))) stats->failed++;
    stats->secondary+=ray.crossings>=2;
    stats->tertiary+=ray.crossings>=3;
    return ray.radiance;
}

/* Two finite differences give the full distortion of a pixel on
 * the source sphere, including anisotropic magnification near caustics. */
typedef struct { double x,y,z; } Vec;
static inline double dot(Vec u,Vec v) { return u.x*v.x+u.y*v.y+u.z*v.z; }
static Vec differential(Sky p,Sky q) {
    return (Vec){q.x-p.x,q.y-p.y,q.z-p.z};
}
static RGB skyfield(Sky p,Vec du,Vec dv) {
    double x=p.x,y=p.y,z=p.z;
    double lat=.28*x+.49*y+.825*z;
    double cloud=fbm(10*x+3,10*y,10*z);
    double dust=fbm(43*x+13,43*y,43*z);
    double band=exp(-25*sq(lat+.04*cloud));
    double veil=exp(-420*sq(lat+.055*cloud+.018*dust));
    double haze=.008*band*exp(.84*cloud+.43*dust)*(1-.81*veil);
    RGB out=mul(blackbody(p.g*11500),.0006+haze);
    out=add(out,mul(blackbody(p.g*3900),.003*band*veil*exp(dust)));
    /* A sparse jittered 3D lattice intersected by the unit sphere, with
     * no polar crowding or longitude seam. Convolve the star profile
     * with the local angular footprint, preserving integrated energy. */
    const double grid=120;
    double uu=dot(du,du),uv=dot(du,dv),vv=dot(dv,dv);
    /* Limit the footprint to the search neighborhood. At extreme
     * compression blend unresolved stars into the diffuse sky. */
    double width=sqrt(uu+vv);
    double resolved=1-smooth((width-.013)/.14);
    if (resolved==0) return mul(out,p.trans*fourth(p.g));
    if (width>.006) {
        double f=.006/width;
        du=(Vec){du.x*f,du.y*f,du.z*f};
        dv=(Vec){dv.x*f,dv.y*f,dv.z*f};
        uu*=f*f; uv*=f*f; vv*=f*f;
        resolved*=sqrt(f);
    }
    x*=grid; y*=grid; z*=grid;
    int ix=floor(x),iy=floor(y),iz=floor(z);
    for (int i=ix-1;i<=ix+1;i++)
    for (int j=iy-1;j<=iy+1;j++)
    for (int k=iz-1;k<=iz+1;k++) {
        uint32_t seed=hash32(i*73856093u ^ j*19349663u ^ k*83492791u);
        if ((seed&255) > 90+80*band) continue;
        double sx=i+random01(seed+1),sy=j+random01(seed+2),sz=k+random01(seed+3);
        double rad=sqrt(sx*sx+sy*sy+sz*sz);
        if (fabs(rad-grid)>.5) continue;
        Vec offset={sx/rad-p.x,sy/rad-p.y,sz/rad-p.z};
        double d2=dot(offset,offset);
        double mag=random01(seed+4);
        double variance=sq(.000135+.000125*fourth(mag));
        const double filter=.175;
        if (d2>16*(variance+filter*(uu+vv))) continue;
        /* Invert the 2x2 covariance in the ray differential basis. */
        double a=variance+filter*uu,b=filter*uv,d=variance+filter*vv;
        double det=a*d-b*b;
        double m=dot(offset,du),n=dot(offset,dv);
        double radius2=(d2-filter*(d*m*m-2*b*m*n+a*n*n)/det)/variance;
        if (radius2>16) continue;
        double peak=resolved*(.18+4.8*pow(mag,14))*variance/sqrt(det);
        double temp=2600+5500*random01(seed+5)+19000*pow(random01(seed+6),8);
        out=add(out,mul(blackbody(temp*p.g),peak*exp(-.5*radius2)));
    }
    return mul(out,p.trans*fourth(p.g));
}

typedef struct {
    Camera cam;
    RGB *img,*resolved;
    Sky *sky;
    atomic_int next;
    int pass;
} Frame;
typedef struct { Frame *frame; Stats stats; } Worker;

static void *render_worker(void *ptr) {
    Worker *w=ptr;
    Frame *fr=w->frame;
    const Camera *c=&fr->cam;
    int W=c->w,H=c->h;
    for (;;) {
        int y=atomic_fetch_add(&fr->next,1);
        if (y>=H) break;
        for (int x=0;x<W;x++) {
            int i=y*W+x;
            if (!fr->pass) {
                fr->img[i]=trace(c,x+.5,y+.5,&w->stats,&fr->sky[i]);
            } else {
                Sky p=fr->sky[i];
                Vec du=differential(p,fr->sky[x==W-1?i-1:i+1]);
                Vec dv=differential(p,fr->sky[y==H-1?i-W:i+W]);
                /* Resolve narrow arcs before tone mapping. Use a rotated
                 * grid on the disk and additional samples on the
                 * capture boundary where image orders pile up. */
                int xm=x?i-1:i,xp=x+1<W?i+1:i,ym=y?i-W:i,yp=y+1<H?i+W:i;
                int boundary=(!p.g!=!fr->sky[xm].g || !p.g!=!fr->sky[xp].g ||
                              !p.g!=!fr->sky[ym].g || !p.g!=!fr->sky[yp].g);
                float peak=lum(fr->img[i])+lum(fr->img[xm])+lum(fr->img[xp])
                          +lum(fr->img[ym])+lum(fr->img[yp]);
                int n=boundary?16:peak*c->exposure>.002?4:0;
                RGB sum={0};
                if (n) {
                    for (int j=0;j<n;j++) {
                        Sky sub;
                        static const int y4[]={1,3,0,2};
                        double sx=(j+.5)/n,sy=((n==4?y4[j]:(5*j+2)%16)+.5)/n;
                        RGB a=trace(c,x+sx,y+sy,&w->stats,&sub);
                        if (sub.g && boundary) a=add(a,skyfield(sub,du,dv));
                        sum=add(sum,a);
                    }
                    sum=mul(sum,1./n);
                } else sum=fr->img[i];
                if (p.g && !boundary) sum=add(sum,skyfield(p,du,dv));
                fr->resolved[i]=mul(sum,c->exposure);
            }
        }
    }
    return NULL;
}

static Stats render(Frame *fr) {
    pthread_t ids[THREADS];
    Worker workers[THREADS];
    for (int t=0;t<THREADS;t++)
        workers[t]=(Worker){fr,{.gmin=INFINITY}};
    for (fr->pass=0;fr->pass<2;fr->pass++) {
        atomic_store(&fr->next,0);
        for (int t=0;t<THREADS;t++) {
            int err=pthread_create(&ids[t],NULL,render_worker,&workers[t]);
            if (err) { fprintf(stderr,"pthread_create: %s\n",strerror(err)); exit(1); }
        }
        for (int t=0;t<THREADS;t++) pthread_join(ids[t],NULL);
    }
    Stats s={.gmin=INFINITY};
    for (int t=0;t<THREADS;t++) {
        Stats a=workers[t].stats;
        s.rays+=a.rays; s.secondary+=a.secondary; s.tertiary+=a.tertiary;
        s.failed+=a.failed; s.err=fmax(s.err,a.err);
        s.gmin=fmin(s.gmin,a.gmin); s.gmax=fmax(s.gmax,a.gmax);
    }
    return s;
}

/* Linear-light optics. Separable Gaussians on progressively coarser
 * grids, with pixel-centered bilinear reconstruction. */
static void gaussian(const RGB *in,RGB *out,int w,int h,int stride,double sigma) {
    int radius=ceil(3*sigma);
    float *weights=allocate(2*radius+1,sizeof(float));
    double sum=0;
    for (int i=-radius;i<=radius;i++) sum+=(weights[i+radius]=exp(-.5*sq(i/sigma)));
    for (int i=0;i<=2*radius;i++) weights[i]/=sum;
    int span=stride==1?w:h;
    for (int i=0;i<w*h;i++) {
        int pos=stride==1?i%w:i/w;
        RGB c={0};
        int lo=pos<radius?-pos:-radius,hi=span-1-pos<radius?span-1-pos:radius;
        for (int j=lo;j<=hi;j++)
            c=add(c,mul(in[i+j*stride],weights[j+radius]));
        out[i]=c;
    }
    free(weights);
}
static void optics(RGB *img,int w,int h) {
    RGB *glow=allocate(w*h,sizeof(RGB));
    RGB *tmp=allocate(w*h,sizeof(RGB)),*a=allocate(w*h,sizeof(RGB));
    const int scales[]={1,4,16,40};
    const float gain[]={.084,.126,.108,.085};
    for (int level=0;level<5;level++) {
        int flare=level==4,scale=flare?1:scales[level], W=w/scale,H=h/scale;
        for (int y=0;y<H;y++) for (int x=0;x<W;x++) {
            RGB c={0};
            for (int j=0;j<scale;j++) for (int i=0;i<scale;i++) {
                RGB p=img[(scale*y+j)*w+scale*x+i];
                double l=lum(p);
                if (flare) p=mul(p,l>2.5?.019*(1-2.5/l):0);
                else p=mul(p,gain[level]*l/(l+.24));
                c=add(c,p);
            }
            a[y*W+x]=mul(c,1./(scale*scale));
        }
        gaussian(a,tmp,W,H,1,flare?70:2.35);
        gaussian(tmp,a,W,H,W,flare?1.05:2.35);
        for (int y=0;y<h;y++) for (int x=0;x<w;x++) {
            double fx=clamp((x+.5)/scale-.5,0,W-1.00001);
            double fy=clamp((y+.5)/scale-.5,0,H-1.00001);
            int i=(int)fy*W+(int)fx;
            RGB b=mix(mix(a[i],a[i+1],fx-(int)fx),
                      mix(a[i+W],a[i+W+1],fx-(int)fx),fy-(int)fy);
            glow[y*w+x]=add(glow[y*w+x],b);
        }
    }
    for (int i=0;i<w*h;i++) img[i]=add(img[i],glow[i]);
    free(glow); free(tmp); free(a);
}
static uint8_t display(double x,double dither) {
    /* Narkowicz ACES fit followed by the piecewise sRGB transfer. */
    x=clamp(x*(2.51*x+.03)/(x*(2.43*x+.59)+.14),0,1);
    x=x<=.0031308?12.92*x:1.055*pow(x,1/2.4)-.055;
    return (uint8_t)clamp(255*x+dither,0,255);
}
static void save(const char *path,RGB *img,int w,int h) {
    FILE *f=fopen(path,"wb");
    if (!f) { perror(path); exit(1); }
    fprintf(f,"P6\n%d %d\n255\n",w,h);
    uint8_t *buf=allocate(w*h,3);
    for (int i=0;i<w*h;i++) {
        RGB a=img[i];
        double d=random01(i);
        buf[3*i]=display(a.r,d);
        buf[3*i+1]=display(a.g,d);
        buf[3*i+2]=display(a.b,d);
    }
    if (fwrite(buf,3,w*h,f)!=(size_t)w*h || fclose(f)) { perror(path); exit(1); }
    free(buf);
}

static Camera camera(int shot,int vertical,double t) {
    Camera c={.shot=shot,.w=vertical?720:1280,.h=vertical?1280:720};
    double f=smooth(t);
    if (shot==PLUNGE) {
        /* Editorial slow motion near the singularity. The flow clock
         * advances with the raindrop's proper time along this path. */
        c.r=10*pow(.03,t);
        if (fabs(c.r-2)<1e-12) c.r=2;
        double depth=log(10/c.r)/log(10/.30);
        c.time=20+2*(pow(10,1.5)-pow(c.r,1.5))/(3*sqrt(2));
        c.inc=78*DEG; c.rout=23;
        c.fov=(71+87*depth+(vertical?-5:0))*DEG;
        c.exposure=.61*pow(1+6/(c.r*c.r+.2),-1.93)*(1+1.35*smooth(1-c.r/1.8));
    } else {
        c.a=shot==HOLLYWOOD?.60:.999;
        c.r=32-11*f;
        c.inc=(85.5+1.5*f)*DEG;
        c.fov=(38+3*f-(vertical?5:0))*DEG;
        c.az=-.46+.92*(.55*t+.45*f);
        c.time=8+51*t;
        c.rout=17;
        c.exposure=shot==HOLLYWOOD?1.36:1.18;
    }
    c.st=sin(c.inc); c.ct=cos(c.inc);
    c.rin=kerr_isco(c.a);
    c.ucap=1/(2+2*cos((2./3)*acos(-c.a)));
    if (shot!=PLUNGE) {
        double a=c.a,r=c.r;
        double sig=r*r+sq(a*c.ct),del=r*r-2*r+a*a,A=sq(r*r+a*a)-del*sq(a*c.st);
        c.alpha=sqrt(sig*del/A); c.omega=2*a*r/A;
        c.pr_scale=sqrt(sig/del); c.pth_scale=sqrt(sig); c.L_scale=c.st*sqrt(A/sig);
    }
    return c;
}

static void frame(Camera c,const char *path) {
    double start=seconds();
    int n=c.w*c.h;
    Frame fr={.cam=c,.img=allocate(n,sizeof(RGB)),.resolved=allocate(n,sizeof(RGB)),.sky=allocate(n,sizeof(Sky))};
    Stats s=render(&fr);
    if (c.shot==KERR) {
        /* Disk alone, before adding sky, optics or display compression. */
        double peak[2]={0};
        for (int i=0;i<n;i++) {
            int side=(i%c.w>=c.w/2);
            peak[side]=fmax(peak[side],lum(fr.img[i]));
        }
        printf("Kerr disk center-ray HDR peaks (left/right) %.5g / %.5g = %.2fx\n",
               peak[0],peak[1],peak[0]/peak[1]);
    }
    optics(fr.resolved,c.w,c.h);
    save(path,fr.resolved,c.w,c.h);
    free(fr.resolved); free(fr.sky); free(fr.img);
    printf("%s  %.3f s  r=%.4f  orbital g=[%.4f,%.4f]  rays=%lu n>=1:%lu n>=2:%lu  "
           "escape radial residual=%.2e  failed=%lu\n",path,seconds()-start,c.r,
           s.gmin,s.gmax,s.rays,s.secondary,s.tertiary,s.err,s.failed);
    fflush(stdout);
    if (s.failed) exit(1);
}

static void make_dir(const char *path) {
    char buf[PATH_MAX];
    if (!*path || strlen(path)>=sizeof(buf)-48) {
        fprintf(stderr,"Invalid output directory\n"); exit(1);
    }
    strcpy(buf,path);
    for (char *p=buf+1;;p++) {
        if (*p && *p!='/') continue;
        char end=*p; *p=0;
        if (mkdir(buf,0755) && errno!=EEXIST) { perror(buf); exit(1); }
        if (!end) break;
        *p=end;
    }
    struct stat st;
    if (stat(buf,&st) || !S_ISDIR(st.st_mode)) {
        fprintf(stderr,"Not a directory: %s\n",buf); exit(1);
    }
}
int main(int argc,char **argv) {
    int test=argc==2 && !strcmp(argv[1],"test");
    int vertical=argc==6 && !strcmp(argv[1],"seq9x16");
    if (!test && !vertical && !(argc==6 && !strcmp(argv[1],"seq16x9"))) {
        fprintf(stderr,"Usage: %s test | {seq16x9|seq9x16} DIR N1 N2 N3\n",argv[0]);
        return 1;
    }
    int count[3]={0};
    if (!test) for (int i=0;i<3;i++) {
        char *end;
        long n=strtol(argv[i+3],&end,10);
        if (end==argv[i+3] || *end || n<0 || n>INT_MAX/3) {
            fprintf(stderr,"Invalid frame count: %s\n",argv[i+3]); return 1;
        }
        count[i]=(int)n;
    }
    const char *dir=test?"/tmp/interstellar_reel/test_kf":argv[2];
    make_dir(dir);
    init_spectra();
    for (unsigned i=0;i<65536;i++) lattice[i]=2*random01(i)-1;
    char path[PATH_MAX];
    if (test) {
        const char *names[]={"01_hollywood","02_real_kerr","03_plunge_horizon","04_plunge_inside"};
        double times[]={.5,.5,log(.2)/log(.03),1};
        for (int i=0;i<4;i++) {
            snprintf(path,sizeof(path),"%s/%s.ppm",dir,names[i]);
            frame(camera(i<2?HOLLYWOOD+i:PLUNGE,0,times[i]),path);
        }
    } else {
        int index=0;
        for (int s=0;s<3;s++) for (int i=0;i<count[s];i++) {
            double t=count[s]>1?(double)i/(count[s]-1):.5;
            snprintf(path,sizeof(path),"%s/frame_%04d.ppm",dir,index++);
            frame(camera(HOLLYWOOD+s,vertical,t),path);
        }
    }
    return 0;
}
