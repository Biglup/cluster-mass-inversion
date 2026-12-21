/**
 * \file bridge.c
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Storage and entry points owned by one WebAssembly instance.
 *
 * \cond LICENSE
 * SPDX-License-Identifier: Apache-2.0
 * Copyright 2026 Biglup Labs
 *
 * Licensed under the Apache License, Version 2.0 (the "License").
 * You may obtain a copy at https://www.apache.org/licenses/LICENSE-2.0
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 * \endcond
 */

/* INCLUDES *********************************************************************/

#include "bridge.h"
#include <cmi/cmi.h>
#include <stddef.h>

/* STATIC VARIABLES *************************************************************/

static double scatter[CMI_NFW_MAX_BINS + (4 * CMI_MAX_MULTIPOLES)];
static double input[(CMI_MAX_PARAMETERS * CMI_MAX_PARAMETERS) + (2 * CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS)];
static double output[CMI_KEEP * CMI_MAX_ROW];
static double parameters[CMI_MAX_PARAMETERS];
static double radii[CMI_MAX_RADII];
static int    expanded_length;

/* PUBLIC FUNCTIONS *************************************************************/

double*
input_buffer(void)
{
  return input;
}

double*
draw_buffer(void)
{
  return output;
}

double*
parameter_buffer(void)
{
  return parameters;
}

int
prepare(int input_length)
{
  expanded_length = 0;

  return cmi_prepare(input, input_length, CMI_MAX_INPUT, &expanded_length);
}

int
projected(int parameter_count, int flags)
{
  int status = CMI_INVALID;

  if ((parameter_count >= 0) && (parameter_count <= CMI_MAX_PARAMETERS))
  {
    status = cmi_predict(input, expanded_length, parameters, parameter_count, flags, output, CMI_MAX_ROW);
  }

  return status;
}

double*
radius_buffer(void)
{
  return radii;
}

int
evaluate_spherical(int parameter_count, int size)
{
  return cmi_spherical_mass(input, expanded_length, parameters, parameter_count, radii, size, output, (2 * CMI_MAX_RADII) - 1);
}

int
solve(int flags, uint32_t seed, int stream, int thin)
{
  return cmi_sample(input, expanded_length, flags, seed, stream, thin, output, CMI_KEEP * CMI_MAX_ROW);
}

int
distances(double z, double omega_m)
{
  cmi_distances_t result;
  const int       status = cmi_distances(z, omega_m, &result);

  if (status == CMI_OK)
  {
    output[0] = result.comoving;
    output[1] = result.angular_diameter;
    output[2] = result.rho_critical;
  }

  return status;
}

int
calibrate(double lens, int count, double omega_m, double reference)
{
  int status = CMI_INVALID;

  if ((count > 0) && (count <= (CMI_MAX_INPUT / 2)))
  {
    cmi_calibration_t result;

    status = cmi_calibrate(lens, input, &input[count], count, omega_m, reference, &result);

    if (status == CMI_OK)
    {
      output[0] = result.sigma_critical;
      output[1] = result.beta_reference;
      output[2] = result.beta;
      output[3] = result.beta2;

      output[4] = result.w;
      output[5] = result.w2;
      output[6] = result.fg;
    }
  }

  return status;
}

double*
scatter_buffer(void)
{
  return scatter;
}

int
lss_covariance(int bins, int samples, int inner_bins)
{
  int status = CMI_INVALID;

  if ((bins > 0) && (bins <= CMI_NFW_MAX_BINS) && (samples >= 2) && (samples <= CMI_MAX_MULTIPOLES))
  {
    const double* inner = (inner_bins == 0) ? NULL : &scatter[bins + (2 * samples)];
    const double* cross = (inner_bins == 0) ? NULL : &scatter[bins + (3 * samples)];

    status = cmi_lss_covariance(
      scatter,
      bins,
      &scatter[bins],
      samples,
      &scatter[bins + samples],
      inner_bins,
      inner,
      cross,
      output,
      CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS);
  }

  return status;
}

int
intrinsic_covariance(int bins, double fraction)
{
  return cmi_intrinsic_covariance(scatter, bins, fraction, output, CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS);
}

int
nfw_profile(double radius, double mass, double concentration, double rho_critical)
{
  cmi_nfw_profile_t result;
  const int         status = cmi_nfw_profile(radius, mass, concentration, rho_critical, &result);

  if (status == CMI_OK)
  {
    output[0] = result.density;
    output[1] = result.enclosed_mass;
    output[2] = result.radius_200c;
    output[3] = result.scale_radius;
  }

  return status;
}

int
nfw_kappa(int bins, double mass, double concentration, double rho_critical, double sigma_critical)
{
  return cmi_nfw_kappa(input, bins, mass, concentration, rho_critical, sigma_critical, output, CMI_MAX_INPUT);
}

int
compose_covariance(int parameter_count, int bins)
{
  int status = CMI_INVALID;

  if ((bins > 0) && (bins <= CMI_NFW_MAX_BINS) && (parameter_count >= bins) && (parameter_count <= CMI_MAX_PARAMETERS))
  {
    const int offset = parameter_count * parameter_count;

    status = cmi_compose_covariance(
      input, parameter_count, &input[offset], &input[offset + (bins * bins)], bins, output, CMI_NFW_MAX_BINS * CMI_NFW_MAX_BINS);
  }

  return status;
}

int
fit_nfw(int bins, double rho_critical, double sigma_critical)
{
  int status = CMI_INVALID;

  if ((bins >= 3) && (bins <= CMI_NFW_MAX_BINS))
  {
    cmi_nfw_fit_t result;

    status = cmi_fit_nfw(input, &input[bins], bins, rho_critical, sigma_critical, &input[2 * bins], &result);

    if (status == CMI_OK)
    {
      output[0] = result.mass_200c;
      output[1] = result.concentration_200c;
      output[2] = result.radius_200c;

      output[3] = result.chi2;
      output[4] = (double)result.dof;
      output[5] = (double)result.evaluations;

      output[6] = (double)result.active_bounds[0];
      output[7] = (double)result.active_bounds[1];

      for (int i = 0; i < bins; i++)
      {
        output[8 + i]        = result.kappa[i];
        output[8 + bins + i] = result.whitened_residuals[i];
      }
    }
  }

  return status;
}

int
nfw_posterior(int bins, double rho_critical, double sigma_critical, int grid_size)
{
  int status = CMI_INVALID;

  if ((bins >= 3) && (bins <= CMI_NFW_MAX_BINS))
  {
    cmi_nfw_posterior_t result;
    const int           offset = 22 + (6 * bins);

    status = cmi_nfw_posterior(
      input,
      &input[bins],
      bins,
      rho_critical,
      sigma_critical,
      &input[2 * bins],
      grid_size,
      &output[offset],
      (CMI_KEEP * CMI_MAX_ROW) - offset,
      &result);

    if (status == CMI_OK)
    {
      output[0] = result.log_normalization;
      output[1] = result.effective_cells;
      output[2] = result.peak_fraction;

      for (int i = 0; i < 4; i++)
      {
        output[3 + i] = result.edge_probability[i];
      }

      for (int i = 0; i < 3; i++)
      {
        output[7 + i]  = result.mass_200c[i];
        output[10 + i] = result.concentration_200c[i];
        output[13 + i] = result.radius_200c[i];
        output[16 + i] = result.mass_500c[i];
        output[19 + i] = result.radius_500c[i];

        for (int j = 0; j < bins; j++)
        {
          output[22 + (3 * j) + i]          = result.enclosed_mass[j][i];
          output[22 + (3 * (bins + j)) + i] = result.projected_mass[j][i];
        }
      }
    }
  }

  return status;
}
