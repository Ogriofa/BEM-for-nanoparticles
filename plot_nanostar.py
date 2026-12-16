"""Near-field map of the superformula gold nanostar computed by mom3d-dielectric (type_surf='sfm')."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

run='.'   # folder with sphere_t3_nodes.txt, sphere_t3_elements.txt and nearfield_dec.dat from the solver
P=np.loadtxt(f'{run}/sphere_t3_nodes.txt',comments='#')*1e9
T=np.loadtxt(f'{run}/sphere_t3_elements.txt',comments='#').astype(int)-1
D=np.loadtxt(f'{run}/nearfield_dec.dat'); x,y=D[:,0]*1e9,D[:,1]*1e9
inside=np.all(D[:,2:]==0,1)
E=np.stack([D[:,2]+1j*D[:,3],D[:,4]+1j*D[:,5],D[:,6]+1j*D[:,7]],1)+np.array([1,0,0])   # add incident field (x-hat at z=0)
M=np.where(inside,np.nan,np.linalg.norm(E,axis=1)); N=int(round(np.sqrt(len(x))))

# particle outline in the z=0 plane (same superformula as sfm_shape.f90)
def R(t,m=5,n1=3,n2=6,n3=6): return (abs(np.cos(m*t/4))**n2+abs(np.sin(m*t/4))**n3)**(-1/n1)
t=np.linspace(0,2*np.pi,2000); Rt=R(t)/R(t).max()*50

fig=plt.figure(figsize=(12,5.2),dpi=140)
gs=fig.add_gridspec(1,2,width_ratios=[1,1.12],wspace=0.02)
ax=fig.add_subplot(gs[0],projection='3d')
tri=Poly3DCollection(P[T],facecolor='#d4a537',edgecolor='#7a5a12',linewidths=0.12)
ls=matplotlib.colors.LightSource(azdeg=315,altdeg=45)
nrm=np.cross(P[T][:,1]-P[T][:,0],P[T][:,2]-P[T][:,0]); nrm/=np.linalg.norm(nrm,axis=1)[:,None]
shade=np.clip(0.35+0.65*np.abs(nrm@np.array([0.4,-0.4,0.82])),0,1)
base=np.array(matplotlib.colors.to_rgb('#d4a537')); tri.set_facecolor(base[None,:]*shade[:,None]); ax.add_collection3d(tri)
ax.set_xlim(-48,48); ax.set_ylim(-48,48); ax.set_zlim(-24,24); ax.set_box_aspect((1,1,0.5),zoom=1.18); ax.view_init(30,-62); ax.set_axis_off()
ax.set_title('Superformula gold nanostar (3,192-triangle mesh)\nm = 5, n = (3, 6, 6); 100 nm across, 40 nm thick',fontsize=10)

ax=fig.add_subplot(gs[1])
im=ax.pcolormesh(x.reshape(N,N),y.reshape(N,N),M.reshape(N,N),cmap='inferno',vmin=0,vmax=np.nanmax(M),shading='nearest')
ax.add_patch(Polygon(np.c_[(1.04*Rt+0.95)*np.cos(t),(1.04*Rt+0.95)*np.sin(t)],closed=True,fc='#d4a537',ec='none'))
ax.set_aspect('equal'); ax.set_xlabel('x (nm)'); ax.set_ylabel('y (nm)')
ax.annotate('',xy=(-58,-70),xytext=(-74,-70),arrowprops=dict(arrowstyle='->',color='w',lw=1.5)); ax.text(-74,-64,r'$\mathbf{E}_{inc}$',color='w',fontsize=10)
ax.text(-74,70,r'$\mathbf{k}_{inc}$ into the page',color='w',fontsize=9,va='center')
cb=fig.colorbar(im,ax=ax,fraction=0.046,pad=0.03); cb.set_label(r'$|\mathbf{E}|\,/\,|\mathbf{E}_{inc}|$')
ax.set_title(f'Near-field enhancement in the mid-plane (z = 0)\n' + r'$\lambda$ = 700 nm, $\varepsilon_{Au}$ = −16.8 + 1.07i; peak ≈ ' + f'{np.nanmax(M):.1f}×',fontsize=10)
plt.savefig('nanostar_nearfield.png',bbox_inches='tight'); print('peak',np.nanmax(M))
