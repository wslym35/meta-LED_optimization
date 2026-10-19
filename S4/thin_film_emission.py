"""
Sapphire-side and air-side PL emission from a QW in Prasad's unpatterned GaN
thin film (dOpt.py lines 537-550): n_sapp=1.77, n_GaN=2.23, d_GaN=1.45 um,
lambda=0.530 um, QW 1.35 um from the sapphire interface (0.10 um from air).

Uses the same reciprocity machinery as the metasurface code (makeS4structure.
struct_2d + directivity.emission_k_2d, in-plane |E|^2 at the QW), with the
ribbon/notch counts set to 0 so the structure is x-y uniform. A uniform film
makes the QW_xy mesh redundant, so one (x,y) point is used.

Sapphire side: plane waves incident from the sapphire (stack as in dOpt.py).
Air side: same film, stack reversed (air | GaN | sapphire), plane waves incident
from air, QW depth measured from the air interface. Plotted intensities are the
raw reciprocity |E_inplane|^2 at the QW for a unit-amplitude incident wave (the
project's convention; no apodization or n*cos(theta) flux weighting).
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import makeS4structure as makeS4
import directivity

directivity.NA = 10  # lift the 1.3 objective cutoff so the full cone is computed

N_SAPP, N_GAN, D_GAN, WL, QW_FROM_SAPP = 1.77, 2.23, 1.45, 0.530, 1.35
NA = 1.3


def base_params(side, n_top=1.0):
    p = {'Fourier-N': 5, 'wavelength': WL, 'reciprocity-N': 52, 'layer-count': 3,
         'period': [10, 10], 'ribbon-count': 0, 'notch-count': 0,
         'layer-thicknesses': [0, D_GAN, 0], 'target-k': (0, 0)}
    if side == 'sapphire':
        p['layer-names'] = ['sapp', 'GaN', 'air']
        p['layer-materials'] = ['sapp', 'GaN', 'vac']
        p['layer-epsilons'] = [N_SAPP**2, N_GAN**2, n_top**2]
        p['n_inc'], p['QW_z'] = N_SAPP, QW_FROM_SAPP
    else:
        p['layer-names'] = ['air', 'GaN', 'sapp']
        p['layer-materials'] = ['vac', 'GaN', 'sapp']
        p['layer-epsilons'] = [n_top**2, N_GAN**2, N_SAPP**2]
        p['n_inc'], p['QW_z'] = n_top, D_GAN - QW_FROM_SAPP
    return p


def scan(side, theta_deg, n_top=1.0):
    p = base_params(side, n_top)
    sim = makeS4.struct_2d(p)
    out = {'s': [], 'p': []}
    for th in theta_deg:
        kx = p['n_inc'] * np.sin(np.deg2rad(th))
        for pol in out:
            out[pol].append(directivity.emission_k_2d(sim, p, [(0.0, 0.0)], [p['QW_z']], kx, 0.0, pol)[0])
    return {k: np.array(v) for k, v in out.items()}


if __name__ == '__main__':
    import sys
    n_top = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0  # index of the medium above the GaN
    tag = '' if n_top == 1.0 else f'_ntop{n_top:g}'
    top_name = 'air' if n_top == 1.0 else f'n={n_top:g} top'
    outdir = os.path.join('..', 'results', 'Prasad-thin-films')
    os.makedirs(outdir, exist_ok=True)
    theta = np.linspace(0, 89, 360)
    data = {'sapphire': scan('sapphire', theta, n_top), 'air': scan('air', theta, n_top)}
    crit_sapp_air = np.rad2deg(np.arcsin(n_top / N_SAPP))
    theta_na = np.rad2deg(np.arcsin(NA / N_SAPP))
    np.savez(os.path.join(outdir, f'thin_film_emission{tag}.npz'), theta=theta,
             sapp_s=data['sapphire']['s'], sapp_p=data['sapphire']['p'],
             air_s=data['air']['s'], air_p=data['air']['p'])

    titles = {'sapphire': 'Sapphire-side emission', 'air': ('Air-side' if n_top == 1.0 else f'Top-side (n={n_top:g})') + ' emission'}
    for side in data:
        d = data[side]
        tot = d['s'] + d['p']
        fig = plt.figure(figsize=(10, 4))
        ax = fig.add_subplot(1, 2, 1)
        ax.plot(theta, d['s'], label='s'); ax.plot(theta, d['p'], label='p')
        ax.plot(theta, tot, 'k--', label='s + p')
        if side == 'sapphire':
            ax.axvline(crit_sapp_air, color='gray', ls=':', label=f'sapp/top crit. {crit_sapp_air:.1f}°')
            ax.axvline(theta_na, color='r', ls=':', label=f'NA 1.3 ({theta_na:.1f}°)')
        ax.set_xlabel('Polar angle in %s (deg)' % ('sapphire' if side == 'sapphire' else top_name))
        ax.set_ylabel(r'Reciprocity $|E_\parallel|^2$ at QW (a.u.)')
        ax.set_title(titles[side]); ax.legend(fontsize=8)
        pax = fig.add_subplot(1, 2, 2, projection='polar')
        t = np.deg2rad(theta)
        pax.plot(t, tot / tot.max(), 'k'); pax.plot(-t, tot / tot.max(), 'k')
        pax.set_theta_zero_location('N'); pax.set_theta_direction(-1)
        pax.set_thetamin(-90); pax.set_thetamax(90)
        pax.set_title('s + p, normalized', fontsize=9)
        fig.suptitle(f'Unpatterned GaN film, λ={WL*1e3:.0f} nm, d={D_GAN} µm, QW {QW_FROM_SAPP} µm above sapphire')
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, f'thin_film_{side}_emission{tag}.png'), dpi=200)
        plt.close(fig)
    for side in data:
        tot = data[side]['s'] + data[side]['p']
        print(side, 'peak at', theta[np.argmax(tot)], 'deg; on-axis/avg-over-angle =', tot[0] / tot.mean())
