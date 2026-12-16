"""Smoke test: run the Columbia BYOT Colab template with its default values (no edits)."""
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
from OpenFUSIONToolkit.TokaMaker.util import create_isoflux, create_power_flux_fun
from OpenFUSIONToolkit import OFT_env

def resize_polygon(points, dx):
    new_points = np.empty(np.shape(points))
    n = np.shape(points)[0]
    for i in range(n):
        last = points[i-1,:]; nxt = points[(i+1)%n,:]
        par = points[i,:]-last; par/= np.linalg.norm(par)
        perp = np.array([par[1], -par[0]])
        temp = points[i,:] + perp*dx
        par_2 = nxt-points[i,:]; par_2/= np.linalg.norm(par_2)
        perp_2 = [par_2[1], -par_2[0]]
        new_points[i, :] = temp + dx/np.dot(perp_2,par)*par + par*dx/np.dot(par_2,perp)*np.dot(par_2,par)
    return new_points

plasma_dx = 0.15; coil_dx = 0.15; vv_dx = 0.15; vac_dx = 0.25
major_radius = 2.9; minor_radius = 1.4; elongation = 1.8; triangularity = 0.5
boundary_pts = create_isoflux(30,major_radius,0.0,minor_radius,elongation,triangularity)
vv_boundary = np.array([[1.0, -3.0], [5.0, -3.0], [5.0, 3.0], [1.0,3.0]])
vv_outer = resize_polygon(vv_boundary, 0.04)
coil_locs = np.array([[1.7,3.5],[1.7,-3.5],[4,4],[4,-4],[5.5,1.5],[5.5,-1.5],[0.5,0.75],[0.5,-0.75]])
mesh = gs_Domain()
mesh.define_region('air',vac_dx,'boundary')
mesh.define_region('vv',vv_dx,'conductor',eta= 6.9E-7)
mesh.define_region('plasma',plasma_dx,'plasma')
for i in range(1,9):
    mesh.define_region('PF_' + str(i),coil_dx,'coil')
mesh.add_annulus(vv_boundary,'plasma',vv_outer,'vv',parent_name='air')
for i in range(1,9):
    mesh.add_rectangle(coil_locs[i-1,0],coil_locs[i-1,1],0.3,0.3,'PF_' + str(i),parent_name='air')
mesh_pts, mesh_lc, mesh_reg = mesh.build_mesh()
coil_dict = mesh.get_coils(); cond_dict = mesh.get_conductors()
myOFT = OFT_env(nthreads=1)
tk = TokaMaker(myOFT)
tk.setup_mesh(mesh_pts, mesh_lc, mesh_reg)
tk.setup_regions(cond_dict=cond_dict,coil_dict=coil_dict)
tk.setup(order=2,F0=1*3)
tk.set_targets(Ip=3E6,pax=8.0E4)
tk.set_profiles(ffp_prof=create_power_flux_fun(40,4.0,1.0),pp_prof=create_power_flux_fun(40,1.5,2.0))
tk.set_isoflux(boundary_pts, weights = 5*np.ones(len(boundary_pts)))
reg = [tk.coil_reg_term({name: 1.0},target=0.0,weight=1.E-1) for name in coil_dict.keys()]
tk.set_coil_reg(reg_terms=reg)
tk.init_psi(major_radius,0.0,minor_radius,elongation,triangularity)
err = tk.solve()
print('err_flag', err)
tk.print_info()
eig_vals, _ = tk.eig_td(omega=-1E4, neigs=10)
gr = -eig_vals[0,0]
ew, _ = tk.eig_wall()
print('growth', gr, 'wall time', 1/ew[1,0], 'FCP', gr/ew[1,0])
fig, ax = plt.subplots()
tk.plot_machine(fig,ax); tk.plot_psi(fig,ax); tk.plot_constraints(fig,ax)
fig.savefig(sys.argv[1] if len(sys.argv)>1 else 'smoke.png', dpi=100)
