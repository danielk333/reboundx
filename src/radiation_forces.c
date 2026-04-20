/**
 * @file    radiation_forces.c
 * @brief   Add radiation forces
 * @author  Dan Tamayo <tamayo.daniel@gmail.com>
 * 
 * @section     LICENSE
 * Copyright (c) 2015 Dan Tamayo, Hanno Rein
 *
 * This file is part of reboundx.
 *
 * reboundx is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * reboundx is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with rebound.  If not, see <http://www.gnu.org/licenses/>.
 *
 * The section after the dollar signs gets built into the documentation by a script.  All lines must start with space * space like below.
 * Tables always must be preceded and followed by a blank line.  See http://docutils.sourceforge.net/docs/user/rst/quickstart.html for a primer on rst.
 * $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
 *
 * $Radiation Forces$       // Effect category (must be the first non-blank line after dollar signs and between dollar signs to be detected by script).
 *
 * ======================= ===============================================
 * Authors                 H. Rein, D. Tamayo
 * Implementation Paper    `Tamayo, Rein, Shi and Hernandez, 2019 <https://ui.adsabs.harvard.edu/abs/2020MNRAS.491.2885T/abstract>`_.
 * Based on                `Burns et al. 1979 <http://labs.adsabs.harvard.edu/adsabs/abs/1979Icar...40....1B/>`_.
 * C Example               :ref:`c_example_rad_forces_debris_disk`, :ref:`c_example_rad_forces_circumplanetary`.
 * Python Example          `Radiation_Forces_Debris_Disk.ipynb <https://github.com/dtamayo/reboundx/blob/master/ipython_examples/Radiation_Forces_Debris_Disk.ipynb>`_,
 *                         `Radiation_Forces_Circumplanetary_Dust.ipynb <https://github.com/dtamayo/reboundx/blob/master/ipython_examples/Radiation_Forces_Circumplanetary_Dust.ipynb>`_.
 * ======================= ===============================================
 * 
 * This applies radiation forces to particles in the simulation.  
 * It incorporates both radiation pressure and Poynting-Robertson drag.
 * Only particles whose `beta` parameter is set will feel the radiation.  
 * 
 * **Effect Parameters**
 * 
 * ============================ =========== ==================================================================
 * Field (C type)               Required    Description
 * ============================ =========== ==================================================================
 * c (double)                   Yes         Speed of light in the units used for the simulation.
 * ============================ =========== ==================================================================
 *
 * **Particle Parameters**
 *
 * If no particles have radiation_source set, effect will assume the particle at index 0 in the particles array is the source.
 *
 * ============================ =========== ==================================================================
 * Field (C type)               Required    Description
 * ============================ =========== ==================================================================
 * radiation_source (int)       No          Flag identifying the particle as the source of radiation.
 * beta (float)                 Yes         Ratio of radiation pressure force to gravitational force. Particles without beta set feel no radiation forces.
 * ============================ =========== ==================================================================
 * 
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "reboundx.h"

static void rebx_add_radiation_forces_variational(struct reb_simulation* const sim, const double c, const int source_index, const int target_index, struct reb_particle* const particles, const int N_real, const double dx, const double dy, const double dz, const double dvx, const double dvy, const double dvz, const double dr, const double rdot, const double a_rad){
    if ((sim->N_var == 0) || (sim->N_var_config == 0 || sim->var_config == NULL)){
        return;
    }

    const double invdr = 1./dr; 
    const double rhatx = dx*invdr;
    const double rhaty = dy*invdr;
    const double rhatz = dz*invdr;

    // a = A*B = A(C*rhat - dv/c)
    const double A = a_rad;
    const double C = 1. - rdot/c;
    const double Bx = C*rhatx - dvx/c;
    const double By = C*rhaty - dvy/c;
    const double Bz = C*rhatz - dvz/c;

    for (unsigned int v=0; v<sim->N_var_config; v++){
        const struct reb_variational_configuration* const vc = &sim->var_config[v];
        if (vc->order != 1){
            continue;
        }
    
        struct reb_particle* const particles_var1 = particles + vc->index; 

        struct reb_particle* pvar = NULL;
        double ddx, ddy, ddz, ddvx, ddvy, ddvz;

        if (vc->testparticle == -1){
            pvar = &particles_var1[target_index];
            ddx = particles_var1[target_index].x - particles_var1[source_index].x;
            ddy = particles_var1[target_index].y - particles_var1[source_index].y;
            ddz = particles_var1[target_index].z - particles_var1[source_index].z;
            ddvx = particles_var1[target_index].vx - particles_var1[source_index].vx;
            ddvy = particles_var1[target_index].vy - particles_var1[source_index].vy;
            ddvz = particles_var1[target_index].vz - particles_var1[source_index].vz;
        } else {
            const int i = vc->testparticle;
            if (target_index != i){
                continue;
            }
            pvar = &particles_var1[0];
            ddx = particles_var1[0].x;
            ddy = particles_var1[0].y;
            ddz = particles_var1[0].z;
            ddvx = particles_var1[0].vx;
            ddvy = particles_var1[0].vy;
            ddvz = particles_var1[0].vz;
        }
        
        const double dr_scalar = (dx*ddx + dy*ddy + dz*ddz)*invdr; // rhat*ddr

        // dA = -2A/dr * ddr
        const double dA = -2.*A*dr_scalar*invdr;

        // dC = -1/c drdot = -1/c * ((dv * ddr + dr * ddv)/r - rdot ddr/dr)
        const double v_dot_dr = dvx*ddx + dvy*ddy + dvz*ddz; // dv * ddr
        const double r_dot_dv = dx*ddvx + dy*ddvy + dz*ddvz; // dr * ddv
        const double drdot = (v_dot_dr + r_dot_dv)*invdr - rdot*dr_scalar*invdr;
        const double dC = -drdot/c;

        // dB = dC*rhat + C*drhat - ddv/c
        const double drhatx = (ddx - rhatx*dr_scalar)*invdr; 
        const double drhaty = (ddy - rhaty*dr_scalar)*invdr;
        const double drhatz = (ddz - rhatz*dr_scalar)*invdr;

        const double dBx = dC*rhatx + C*drhatx - ddvx/c;
        const double dBy = dC*rhaty + C*drhaty - ddvy/c;
        const double dBz = dC*rhatz + C*drhatz - ddvz/c;

        // da = dA*B + A*dB
        pvar->ax += dA*Bx + A*dBx;
        pvar->ay += dA*By + A*dBy;
        pvar->az += dA*Bz + A*dBz;
    }
}

static void rebx_calculate_radiation_forces(struct rebx_extras* const rebx, struct reb_simulation* const sim, const double c, const int source_index, struct reb_particle* const particles, const int N_real){
    const struct reb_particle source = particles[source_index];
    const double mu = sim->G*source.m;

    for (int i=0;i<N_real;i++){
        
        if(i == source_index) continue;
        
        const double* beta = rebx_get_param(rebx, particles[i].ap, "beta");
        if(beta == NULL) continue; // only particles with beta set feel radiation forces
        
        const struct reb_particle p = particles[i];
        const double dx = p.x - source.x; 
        const double dy = p.y - source.y;
        const double dz = p.z - source.z;
        const double dr = sqrt(dx*dx + dy*dy + dz*dz); // distance to star
        
        const double dvx = p.vx - source.vx;
        const double dvy = p.vy - source.vy;
        const double dvz = p.vz - source.vz;
        const double rdot = (dx*dvx + dy*dvy + dz*dvz)/dr; // radial velocity
        const double a_rad = *beta*mu/(dr*dr);

        // Equation (5) of Burns, Lamy & Soter (1979)

        particles[i].ax += a_rad*((1.-rdot/c)*dx/dr - dvx/c);
        particles[i].ay += a_rad*((1.-rdot/c)*dy/dr - dvy/c);
        particles[i].az += a_rad*((1.-rdot/c)*dz/dr - dvz/c);

        // First order variational equations
        rebx_add_radiation_forces_variational(sim, c, source_index, i, particles, N_real, dx, dy, dz, dvx, dvy, dvz, dr, rdot, a_rad);
	}
}

void rebx_radiation_forces(struct reb_simulation* const sim, struct rebx_force* const radiation_forces, struct reb_particle* const particles, const int N){
    struct rebx_extras* const rebx = sim->extras;
    double* c = rebx_get_param(rebx, radiation_forces->ap, "c");
    if (c == NULL){
        reb_simulation_error(sim, "Need to set speed of light in radiation_forces effect.  See examples in documentation.\n");
        return;
    }
    
    int source_found=0;
    for (int i=0; i<N; i++){
        if (rebx_get_param(rebx, particles[i].ap, "radiation_source") != NULL){
            source_found = 1;
            rebx_calculate_radiation_forces(rebx, sim, *c, i, particles, N);
        }
    }
    if (!source_found){
        rebx_calculate_radiation_forces(rebx, sim, *c, 0, particles, N);    // default source to index 0 if "radiation_source" not found on any particle
    }
}

double rebx_rad_calc_beta(const double G, const double c, const double source_mass, const double source_luminosity, const double radius, const double density, const double Q_pr){
    return 3.*source_luminosity*Q_pr/(16.*M_PI*G*source_mass*c*density*radius);   
}
double rebx_rad_calc_particle_radius(const double G, const double c, const double source_mass, const double source_luminosity, const double beta, const double density, const double Q_pr){
    return 3.*source_luminosity*Q_pr/(16.*M_PI*G*source_mass*c*density*beta);
}

