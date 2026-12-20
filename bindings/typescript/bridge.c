/** @file bridge.c
 * The WebAssembly instance owns its scratch storage for one computation.
 */
#include <cmi/simple/simple.h>
double* input_buffer(void);
double* draw_buffer(void);
double* parameter_buffer(void);
int prepare(int n);
int projected(int n, int flags);
int solve(int flags, uint32_t seed, int stream, int thin);

static double input[CMI_MAX_INPUT];
static double output[CMI_KEEP * CMI_MAX_ROW];
static double parameters[71];
static int length;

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
