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
static double parameters[71];
static int length;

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
prepare(int n)
{
  length = 0;
  return cmi_prepare(input, n, CMI_MAX_INPUT, &length);
}

int
projected(int n, int flags)
{
  int status = CMI_INVALID;
  if ((n >= 0) && (n <= 71))
  {
    status = cmi_predict(input, length, parameters, n, flags, output, CMI_MAX_ROW);
  }
  return status;
}

int
solve(int flags, uint32_t seed, int stream, int thin)
{
  return cmi_sample(input, length, flags, seed, stream, thin, output, CMI_KEEP * CMI_MAX_ROW);
}
