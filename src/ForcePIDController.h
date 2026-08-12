// Copyright Leuphana Lüneburg, SSMP

// This file is part of FE-SPH-GPU

// FE-SPH-GPU is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.

// FE-SPH-GPU is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with FE-SPH-GPU.  If not, see <http://www.gnu.org/licenses/>.

#ifndef ForcePIDController_H_
#define ForcePIDController_H_

#include <algorithm> // for std::clamp
#include <cmath>     // for std::floor
#include <cstdio>    // for FILE operations
#include "types.h"   // for mathematical operations

extern float_x global_time_dt;
extern float_x global_Vsf;
class ForcePIDController
{
public:
    ForcePIDController()
    {
        m_PIDp = fopen(file_path, "w+");
        if (m_PIDp != nullptr)
        {
            if (fseek(m_PIDp, 0, SEEK_END) == 0 && ftell(m_PIDp) == 0)
            {
                fprintf(m_PIDp, "ct,fz_target,fz_measured,Kp * error,Ki * integral,Kd * derivative,velocity\n");
                fflush(m_PIDp);
            }
        }
    }

    ~ForcePIDController()
    {
        if (m_PIDp != nullptr)
        {
            fclose(m_PIDp);
        }
    }

    ForcePIDController(const ForcePIDController &) = delete;
    ForcePIDController &operator=(const ForcePIDController &) = delete;

    void computeVelocity(float_x ct, float_x &fz_measured, float_x &velocity_command)
    {
        if (ct + 1.e-12 >= next_log_ct)
        {
            dt = ct - last_logged_ct;

            bool target_changed = false;
            /*if (ct > 3.5 && fz_target != -12.0)
            {
                fz_target = -12.0; // Update target force after the heating phase
                integral = 0.0;
                target_changed = true;
            }*/

            // Time-varying target force

            // Error signal
            float_x error = fz_target - fz_measured * 1e-9; // Convert g mm to kN

            // Derivative term
            float_x derivative = target_changed ? 0.0 : (error - prev_error) / dt;

            // Saturation-aware anti-windup: accept the candidate integral only
            // when it does not drive an already saturated output farther into
            // saturation. Keep the integral bounds as a secondary safety limit.
            float_x candidate_integral = std::clamp(integral + error * dt, I_min, I_max);
            float_x candidate_output = Kp * error + Ki * candidate_integral + Kd * derivative;

            bool pushes_further_high = candidate_output > vel_max && Ki * error > 0.0;
            bool pushes_further_low = candidate_output < vel_min && Ki * error < 0.0;

            if (!pushes_further_high && !pushes_further_low)
            {
                integral = candidate_integral;
            }

            float_x output = Kp * error + Ki * integral + Kd * derivative;

            // Save error for next cycle
            prev_error = error;

            // Clamp velocity to safe bounds
            velocity_command =  std::clamp(output, vel_min, vel_max); // change the direction

            if (m_PIDp != nullptr)
            {
                fprintf(m_PIDp, "%lf,%lf,%lf,%lf,%lf,%lf,%lf\n",
                        ct,
                        fz_target,
                        fz_measured * 1e-9, // Convert to kN    
                        Kp * error,
                        Ki * integral,
                        Kd * derivative,
                        velocity_command); // plot the velocity in the opposite direction to match the physical movement

                fflush(m_PIDp);
            }

            next_log_ct = (std::floor(ct / log_interval) + 1.) * log_interval;
            last_logged_ct = ct;
            //fz_measured = 0.0; // Reset the measured force after logging
        }
    }

private:
    float_x Kp = 0.5f, Ki = 0.05f, Kd = 0.0f;
    float_x dt = 0.0; // for the PID control loop
    float_x vel_min = -4., vel_max = 4.0;
    float_x fz_target = -12.0; // Target force in KN
    float_x I_max = 10000.0;       // Maximum integral term to prevent windup
    float_x I_min = -10000.0;      // Minimum integral term to prevent windup
    float_x integral = 0.0;
    float_x prev_error = 0.0;
    float_x log_interval = 0.01;
    float_x next_log_ct = 0.01;
    float_x last_logged_ct = 0.0;
    const char *file_path = "Results_summary/PID_extrusion_log.csv";
    FILE *m_PIDp = 0;
};

#endif
