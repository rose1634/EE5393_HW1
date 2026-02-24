// ----------------------------------------------------------------------------------------------------------------
// file           | aleae_stoch.cc
// procedure(s)   | aleae_stoch
// project        | Probabilistic Analysis of Chemical Reactions (Bio Ludo Aleae)
// author(s)      | Marc Riedel 
// affiliation(s) | Electrical and Computer Engineering, University of Minnesota 
// created        | 2006/01/11
// modified       | 2006/01/11
// copyright      | University of Minnesota (c) 2006
// ----------------------------------------------------------------------------------------------------------------


# include "aleae.h"

// ----------------------------------------------------------------------------------------------------------------
// description  | generate a trajectory 
// calls        | nothing
// called by    | main
// ----------------------------------------------------------------------------------------------------------------

void
aleae_stoch(const biocr_t           biocr, // reactions
            const stoch_param_t     param, // simulation parameters
                  vector<unsigned> &S,     // given: initial state, returns final state
                  stoch_stats_t    &stats) // simulation statistics
{

   // -------------------------------------------------------------------------------------------------------------
   // while reactions can proceed and none of the thresholds have been reached

   const vector<thresh_t> &T = biocr.T; // thresholds
   const vector<react_t > &R = biocr.R; // reactions

   bool   done = false; 
   while (!done && (param.time_lt < 0 || stats.time < param.time_lt)) {

      // ----------------------------------------------------------------------------------------------------------
      // compute a[i]'s
      
      vector<double> a(R.size());  // one a[i] per reaction
      double         A = 0;        // sum of the a[i]'s

      if (param.print & PRINT_STATES) {
         cout << "S [";
         for (unsigned j = 0; j < S.size(); j++) {
            cout << setw(3) << S[j];
            if (j < S.size() - 1) cout << ", ";
         }
         cout << "]" << endl;
      }
      
      // for each reaction
      done = true;
      for (unsigned i = 0; i < R.size(); i++) {
         
         a[i] = R[i].rate;
         
         // for each reactant
         bool possible = true;
         for (unsigned j = 0; possible && j < R[i].react.size(); j++) {
            
            unsigned x = S[R[i].react[j].first]; // quantity present
            unsigned c = R[i].react[j].second;   // quantity required
            
            if (x < c) {
               possible = false;
               a[i] = 0;
            } else {
               a[i] *= choose(x, c);
            }
         }
         if (possible) done = false;
         A += a[i];
      }

      if (param.print & PRINT_TRACE) {
         cout << "Pr [";
         for (unsigned j = 0; j < a.size(); j++) {
            cout << setw(3) << a[j];
            if (j < a.size() - 1) cout << ", ";
         }
         cout << "]" << endl;
      }
      
      if (done) {

         if (param.print & PRINT_TERMINAL) {
            cout << "no further reactions are possible" << endl;
         }

      } else {
         
         // -------------------------------------------------------------------------------------------------------
         // choose the next reaction, i
         
         unsigned    i;
         double s = 0;
         //double r = rand()/(double)RAND_MAX;
         double r = rand()/(RAND_MAX + 1.0);
         
         // for each reaction
         bool found = false;
         for (unsigned j = 0; !found && j < a.size(); j++) {
            s += a[j]/A;
            if (s >= r) {
               found = true;
               i     = j;
            }
         }
         assert(found);
         if (param.print & PRINT_TRACE) {
            cout << "chose R" << i << endl;
         }

         // -------------------------------------------------------------------------------------------------------
         // choose the reaction time
         
         if (param.time_lt >= 0) {
            r  = rand()/(double)RAND_MAX;
            stats.time += (-1/A)*log(r);
            if (param.print & PRINT_TRACE) {
               cout << "chose tau " << (-1/A)*log(r) << endl;
            }
         }
         
         // -------------------------------------------------------------------------------------------------------
         // excute reaction
         
         for (unsigned j = 0; j < R[i].delta.size(); j++) {
            unsigned k = R[i].delta[j].first;
            S[k] += R[i].delta[j].second;
         }
         
         // -------------------------------------------------------------------------------------------------------
         // check thresholds
         
         for (unsigned i = 0; !done && i < T.size(); i++) {
            bool exceeds = false;
            switch(T[i].c) {
            case THRESH_LT:
                 if (S[T[i].i] < T[i].t) exceeds = true; 
                 break;
            case THRESH_LE:
                 if (S[T[i].i] <= T[i].t) exceeds = true; 
                 break;
            case THRESH_GE:
                 if (S[T[i].i] >= T[i].t) exceeds = true; 
                 break;
            case THRESH_GT:
                 if (S[T[i].i] > T[i].t) exceeds = true; 
                 break;
            default:
                 cerr << "error: invalid threshold code" << endl;
                 exit(1);
           }
           if (exceeds) {
               done = true;
               if (param.print & PRINT_STATES) {
                  cout << "S [";
                  for (unsigned j = 0; j < S.size(); j++) {
                     cout << setw(3) << S[j];
                     if (j < S.size() - 1) cout << ", ";
                  }
                  cout << "]" << endl;
               }
               if (param.print & PRINT_TERMINAL) {
                  cout << "state exceeds a threshold" << endl;
               }
            }
         }
         
         // -------------------------------------------------------------------------------------------------------

         stats.event_ct++;
      }
   }
}

// Code below is used for problem 1b and is modified to run exactly seven reaction firings.

/*
// ----------------------------------------------------------------------------------------------------------------
// file           | aleae_stoch.cc
// procedure(s)   | aleae_stoch
// project        | Probabilistic Analysis of Chemical Reactions (Bio Ludo Aleae)
// author(s)      | Marc Riedel (original), modified for fixed-event simulation for HW 1(b)
// affiliation(s) | Electrical and Computer Engineering, University of Minnesota
// created        | 2006/01/11
// modified       | 2026/02/23  (fixed-step mode + safe signed updates)
// copyright      | University of Minnesota (c) 2006
// ----------------------------------------------------------------------------------------------------------------

# include "aleae.h"

// For Homework 1(b): run exactly this many reaction firings
static const unsigned FIXED_EVENT_COUNT = 7;

// ----------------------------------------------------------------------------------------------------------------
// description  | generate a trajectory
// notes        | Modified to:
//               - execute exactly FIXED_EVENT_COUNT reactions (or stop early if none possible)
//               - ignore thresholds (since 1b asks for distribution after N firings)
//               - avoid unsigned wraparound when applying negative deltas
// ----------------------------------------------------------------------------------------------------------------

void
aleae_stoch(const biocr_t           biocr, // reactions
            const stoch_param_t     param, // simulation parameters
                  vector<unsigned> &S,     // given: initial state, returns final state
                  stoch_stats_t    &stats) // simulation statistics
{
   const vector<react_t > &R = biocr.R; // reactions

   stats.event_ct = 0;
   // stats.time is unused for fixed-event simulations; leave as-is

   // -------------------------------------------------------------------------------------------------------------
   // Run until we have executed FIXED_EVENT_COUNT reactions, or no reaction can proceed
   // -------------------------------------------------------------------------------------------------------------

   while (stats.event_ct < FIXED_EVENT_COUNT) {

      // ----------------------------------------------------------------------------------------------------------
      // compute propensities a[i]
      vector<double> a(R.size(), 0.0);
      double A = 0.0;

      if (param.print & PRINT_STATES) {
         cout << "S [";
         for (unsigned j = 0; j < S.size(); j++) {
            cout << setw(3) << S[j];
            if (j < S.size() - 1) cout << ", ";
         }
         cout << "]" << endl;
      }

      bool any_possible = false;

      for (unsigned i = 0; i < R.size(); i++) {

         double ai = R[i].rate;
         bool possible = true;

         // for each reactant: multiply by combinatorial factor choose(x, c)
         for (unsigned j = 0; possible && j < R[i].react.size(); j++) {

            unsigned species = R[i].react[j].first;
            unsigned c       = R[i].react[j].second;

            unsigned x = S[species];

            if (x < c) {
               possible = false;
               ai = 0.0;
            } else {
               ai *= choose(x, c);
            }
         }

         if (possible && ai > 0.0) any_possible = true;

         a[i] = ai;
         A   += ai;
      }

      if (param.print & PRINT_TRACE) {
         cout << "Pr [";
         for (unsigned j = 0; j < a.size(); j++) {
            cout << setw(10) << a[j];
            if (j < a.size() - 1) cout << ", ";
         }
         cout << "]" << endl;
      }

      // If nothing can fire, stop early
      if (!any_possible || A <= 0.0) {
         if (param.print & PRINT_TERMINAL) {
            cout << "no further reactions are possible (stopping early at "
                 << stats.event_ct << " events)" << endl;
         }
         break;
      }

      // ----------------------------------------------------------------------------------------------------------
      // choose next reaction i by roulette wheel
      unsigned chosen = 0;
      double r = rand() / (double)RAND_MAX;
      double s = 0.0;

      bool found = false;
      for (unsigned j = 0; !found && j < a.size(); j++) {
         s += a[j] / A;
         if (s >= r) {
            chosen = j;
            found  = true;
         }
      }
      if (!found) {
         // numerical edge case: if r is extremely close to 1 and rounding prevents s>=r
         chosen = (unsigned)a.size() - 1;
      }

      if (param.print & PRINT_TRACE) {
         cout << "chose R" << chosen << endl;
      }

      // ----------------------------------------------------------------------------------------------------------
      // execute reaction: apply signed deltas SAFELY (avoid unsigned wraparound)
      for (unsigned j = 0; j < R[chosen].delta.size(); j++) {

         unsigned k = R[chosen].delta[j].first;
         int      d = R[chosen].delta[j].second;  // signed delta (can be negative)

         int new_val = (int)S[k] + d;
         if (new_val < 0) {
            // This should not happen if propensities were computed correctly,
            // but guard anyway to prevent wraparound.
            new_val = 0;
         }
         S[k] = (unsigned)new_val;
      }

      stats.event_ct++;
   }

   // Threshold checking and time evolution intentionally removed for HW 1(b).
}
   */