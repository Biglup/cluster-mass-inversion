/**
 * \file error.h
 * \author Angel Castillo <angel.castillob@protonmail.com>
 * \brief Status values returned by every public C function.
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

#ifndef BIGLUP_LABS_LIB_INCLUDE_CMI_ERROR_H
#define BIGLUP_LABS_LIB_INCLUDE_CMI_ERROR_H

/* CONSTANTS ********************************************************************/

/**
 * \brief Status values returned by every public C function.
 */
enum
{
  /**
   * \brief All requested outputs are valid.
   */
  CMI_OK = 0,

  /**
   * \brief Invalid pointer, profile, flag, sampling control or parameter vector.
   */
  CMI_INVALID = 1,

  /**
   * \brief The initial state for this stream has no finite likelihood.
   */
  CMI_INITIALIZATION_FAILED = 2,

  /**
   * \brief A caller buffer or the compiled response limit is too small.
   */
  CMI_CAPACITY = 3,

  /**
   * \brief Integration produced a nonfinite response coefficient.
   */
  CMI_NUMERIC = 4
};

#endif // BIGLUP_LABS_LIB_INCLUDE_CMI_ERROR_H
