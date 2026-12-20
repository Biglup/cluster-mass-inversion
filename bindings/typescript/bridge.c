/**
 * \file bridge.c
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

/* STATIC VARIABLES *************************************************************/

static double input[CMI_MAX_INPUT];
static double output[CMI_KEEP * CMI_MAX_ROW];
static double parameters[CMI_MAX_PARAMETERS];
static int expanded_length;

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

int
solve(int flags, uint32_t seed, int stream, int thin)
{
  return cmi_sample(input, expanded_length, flags, seed, stream, thin, output, CMI_KEEP * CMI_MAX_ROW);
}

int
distances(double z, double omega_m)
{
  cmi_distances_t result;
  const int status = cmi_distances(z, omega_m, &result);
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
