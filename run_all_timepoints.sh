#!/bin/bash
set -e

# Run tests with predefined test names for each iteration
# Generate random numbers in Python using [np.random.randint(10**7) for i in range(25)]

# run_all_timepoint.sh
# This is the primary run timepoint with pre-defined randomly generated seeds. DO NOT CHANGE THESE SEED IDS!

#full 25 run:
#seed_array=(506239 923180 1027114 5713566 1487307 3918556 9881035 2173291 3141774 8785002 7145648 6780264 637999 4597512 1350144 1448907 1432307 435612 2803573 3757229 6679153 8977913 3814528 4666589 8476668) #array without repeats

#initial test seed run;
seed_array=(506239)

# individual timepoints
test_names=("P0_D1") # HEALTHY
#test_names=("P45_D1") # MILD DEGENERATION
#test_names=("P63_D1") # SEVERE DEGENERATION
#test_names=("P112_D1") # EXTREME DEGENERATION

# combined timepoints
#test_names=("P63_D1" "P112_D1") # SEVERE & SEVERE DEGENERATION 
#test_names=("P45_D1", "P63_D1" "P112_D1") # MILD, SEVERE & SEVERE DEGENERATION 
#test_names=("P0_D1", "P45_D1" "P63_D1" "P112_D1")  # ALL DISEASE TIMEPOINTS

# Run through each test using the seed_array
for i in "${!test_names[@]}"; do
    test_name="${test_names[i]}"
    echo "Running test iteration $test_name"
    counter=1
    for seed in "${seed_array[@]}"; do
        
        # for each seed run create_cpg .py file for it. 
        python3 create_cpg.py "$seed" "$test_name"
        echo "Seed $seed (Iteration $counter of test $test_name)"
        ((counter++))
    done
    echo "Test iteration $test_name complete."
done

echo "Done."
