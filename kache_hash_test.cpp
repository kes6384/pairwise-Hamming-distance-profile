//Algorithm for finding the Hammond Distance profile of a given sequence
//Uses popcount method
//Includes sketching and multithreaded options
//Takes FASTA files as input and supports k<=128
//Outputs a text file representing the histogram of Hammond Distances between k-mers
//Sketch versions make use of MurmurHash3 by Austin Appleby https://github.com/aappleby/smhasher/tree/master
//unordered_dense hash table from https://github.com/martinus/unordered_dense
//kache-hash from https://github.com/jamshed/kache-hash

#include <iostream>
#include <fstream>
#include <cmath>
#include <cstdint>
#include <bitset>
#include <random>
#include <omp.h>
#include <vector>
#include <climits>
#include <iomanip>
#include <chrono>
#include <algorithm>
#include <unordered_map>
#include "kache_hash/kache_hash.hpp" // https://github.com/jamshed/kache-hash
#include "unordered_dense.h" // https://github.com/martinus/unordered_dense
#include "MurmurHash3.cpp" // https://github.com/aappleby/smhasher/tree/master
#include "parseFASTA.cpp" // Simple FASTA parser

#define HD_FUNC hdPC

using namespace std;

// Struct for storing k-mers with k <= 128
struct uint128 {
    // Each k-mer is 2-bit encoded, so need 256 bits for 128 characters
    uint64_t fullKmer[4] = {0,0,0,0};
};
// How many elements of fullKmer are actually needed
int maxNum;

// Masks used for popcount method
uint64_t popMask;
uint64_t popMask2;

const unsigned char seq_nt4_table[256] = { // translate ACGT/U to 0123
	0, 1, 2, 3,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

// Returns HD of kmer1 and kmer2
// Uses bit manipulation and popcount
int hdPC(uint128 kmer1, uint128 kmer2)
{
  int dist = 0;

  uint128 subseq1_oddBit;
  uint128 subseq1_evenBit;
  uint128 subseq2_oddBit;
  uint128 subseq2_evenBit;

  uint128 xor_firstBits;
  uint128 xor_secondBits;

  uint128 orResult;

  for(int i=0; i < maxNum+1; i++)
  {
    // Mask bits to separate first and second bits of each character for each subsequence
    subseq1_oddBit.fullKmer[i] = kmer1.fullKmer[i] & popMask;
    subseq2_oddBit.fullKmer[i] = kmer2.fullKmer[i] & popMask;
    subseq1_evenBit.fullKmer[i] = kmer1.fullKmer[i] & popMask2;
    subseq2_evenBit.fullKmer[i] = kmer2.fullKmer[i] & popMask2;

    // XOR each masked subsequence to compare first and second bits
    // XOR result is 0 if the bits match
    xor_firstBits.fullKmer[i] = subseq1_oddBit.fullKmer[i] ^ subseq2_oddBit.fullKmer[i];
    xor_secondBits.fullKmer[i] = (subseq1_evenBit.fullKmer[i] ^ subseq2_evenBit.fullKmer[i]) << 1;

    // NOR = 1 if both bits for the character matched = the character matched
    // ~NOR = 1 if the characters did not match
    // popcount(~nor) = number of characters that did not match
    // ~nor = or
    orResult.fullKmer[i] = xor_firstBits.fullKmer[i] | xor_secondBits.fullKmer[i];

    dist += std::popcount(orResult.fullKmer[i]);
  }

  return dist;
}

// Output array of Hamming distance counts to a text file
// dists - array of Hamming distance counts
// len - length of array of Hamming distance counts (equivalent to k-mer size, since max HD is k)
// outFile - file results are written to
void output(uint64_t *dists , int len , char* outFile)
{
  ofstream out(outFile);

  out << "Hamming Distance : Number of Pairs" << endl;
  for(int i=1; i<=len; i++)
  {
      out << i << " : " << (uint64_t)(dists[i]) << endl;
  }

  out.close();
}

// Output array of Hamming distance counts to a text file
// dists - array of Hamming distance counts
// len - length of array of Hamming distance counts (equivalent to k-mer size, since max HD is k)
// rate - sampling rate (theta1 * theta2)
// outFile - file results are written to
void outputSketch(uint64_t *dists , int len , double rate , char* outFile)
{
  ofstream out(outFile);
  out << "Hamming Distance : Number of Pairs" << endl;
  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  for(int i=1; i<=len; i++)
  {
      out << i << " : " << round(((double)dists[i]/(2.0 * rate))) << endl;
  }

  out.close();
}

// Compute full HD profile of sequence with no sketching, no multithreading
// kVal - k
// seqLen - length of sequence
// seq - sequence to analyze
// dists - array to store HDs in
void regularVer(int kVal, unsigned int seqLen , char* seq , uint64_t* dists)
{
    //unsigned int numKmers = (seqLen - kVal) + 1;
    // Create table
    kache_hash::Kmer_Map<32, uint32_t> kmers(100'000'000);

    const auto token = kmers.register_user();
    // Fill table with k-mers and counts of their occurrences
    auto start(std::chrono::high_resolution_clock::now());
    unsigned int numKmers = kmers.upsert(seq, seqLen, [](const uint64_t c){ return c + 1; }, 1, token);
    auto end(std::chrono::high_resolution_clock::now());
    auto duration(std::chrono::duration_cast<std::chrono::nanoseconds>(end - start));
    std::cout << "Duration of upsert: " << duration.count() << " ns\n";

    // Calculate HD for each pair
    //template <typename F> void for_each(const F& f, std::size_t w_c, std::size_t w_id) const;
    std::vector<uint64_t> kmersVector(numKmers+1);
    std::vector<uint64_t> counts(numKmers+1);
    unsigned int count = 0;
    auto start2(std::chrono::high_resolution_clock::now());
    kmers.for_each([&kmersVector , &count , &counts](const kache_hash::avx2::Kmer<32>& x, const uint64_t c){ count++; kmersVector[count] = x.as_int(); counts[count] = c; } , 1 , 0);
    auto end2(std::chrono::high_resolution_clock::now());
    auto duration2(std::chrono::duration_cast<std::chrono::nanoseconds>(end2 - start2));
    std::cout << "Duration of for_each: " << duration2.count() << " ns\n";
    cout << "number of k-mers: " << numKmers << endl;
    cout << "count: " << count << endl;
    auto start3(std::chrono::high_resolution_clock::now());
    for (unsigned int i=0; i<numKmers; i++)
    {
        uint128 kmer1 = {kmersVector[i]};
        unsigned int count1 = counts[i];
        for(unsigned int j=i+1; j<numKmers; j++)
        {
            uint128 kmer2 = {kmersVector[j]};
            dists[HD_FUNC(kmer1 , kmer2)] += (count1 * counts[j]);
        }
    }
    auto end3(std::chrono::high_resolution_clock::now());
    auto duration3(std::chrono::duration_cast<std::chrono::nanoseconds>(end3 - start3));
    std::cout << "Duration of for loops: " << duration3.count() << " ns\n";

    /*if(kVal <= 32)
    {
        ankerl::unordered_dense::map<uint64_t , unsigned int> kmers;
        numKmers = store32mers(&kmers , kVal , seqLen , seq);
        //cout << numKmers << endl;
        for(auto kmer1=kmers.begin(); kmer1!=kmers.end(); ++kmer1)
        {
            for(auto kmer2=kmer1; kmer2!=kmers.end(); ++kmer2)
            {
                //cout << kmer1->first << " , " << kmer2->first << " = " << HD_FUNC(uint128 {kmer1->first} , uint128 {kmer2->first}) << endl;
                //cout << kmer2->first << " appears " << kmer2->second << " times" << endl;
                //cout << kmer2->first << endl;
                //cout << "start" << endl;
                dists[HD_FUNC(uint128 {kmer1->first} , uint128 {kmer2->first})] += (kmer1->second)*(kmer2->second);
                //cout << "end" << endl;
            }
        }
    }
    else
    {
        uint128 *kmers = (uint128*)calloc(numKmers , sizeof(uint128));
        // Iterate through and store k-mers
        numKmers = storeKmers(kmers , kVal , seqLen , seq);
        // Calculate HD for each pair
        for (unsigned int i=0; i<numKmers; i++)
        {
            for(unsigned int j=i+1; j<numKmers; j++)
            {
                dists[HD_FUNC(kmers[i]  , kmers[j])] ++;
            }
        }
        free(kmers);
    }*/
}

void printHelp()
{
    ifstream instructions("helpInstructs.txt");
    if(!instructions)
        return;

    string nextLine;
    while (getline(instructions , nextLine))
    {
        cout << nextLine << endl;
    }
    instructions.close();
}

int main(int argc, char* argv[]) {
    char* inptFile;
    char* outptFile;
    unsigned int seqLen = UINT_MAX - 1; // Default = read entire input file
    int kVal = 0;
    // Default is full profile with no multithreading
    double theta1 = 1.0;
    double theta2 = 1.0;
    int numThreads = 1;

    // parse arguments
    for (int i = 1; i < argc; i++)
    {
        string arg = argv[i];

        if(arg == "-h" || arg == "--help")
        {
            printHelp();
            return 0;
        }

        if(arg == "-i") //input file
        {
            if(argc <= (i + 1))
            {
                cout << "ARGUMENT ERROR" << endl;
                printHelp();
                return 1;
            }
            inptFile = argv[++i];
        }
        else if(arg == "-o") //output file
        {
            if(argc <= (i + 1))
            {
                cout << "ARGUMENT ERROR" << endl;
                printHelp();
                return 1;
            }
            outptFile = argv[++i];
        }
        else if(arg == "-l") //sequence length
        {
            if(argc <= (i + 1))
            {
                cout << "ARGUMENT ERROR" << endl;
                printHelp();
                return 1;
            }
            seqLen = strtoul(argv[++i] , nullptr , 10);
        }
        else if(arg == "-k") //k-mer length
        {
            if(argc <= (i + 1))
            {
                cout << "ARGUMENT ERROR" << endl;
                printHelp();
                return 1;
            }
            kVal = atoi(argv[++i]);
        }
        else if(arg == "-t") //multithreading
        {
            if(argc <= (i + 1))
            {
                cout << "ARGUMENT ERROR" << endl;
                printHelp();
                return 1;
            }
            numThreads = atoi(argv[++i]);
        }
        else if(arg == "-s") //sketch
        {
            if(argc <= (i + 1))
            {
                cout << "ARGUMENT ERROR" << endl;
                printHelp();
                return 1;
            }
            // If one paramter given, assume both theta are equal
            theta1 = atof(argv[++i]);
            theta2 = theta1;
            // Both thetas are specified
            if((argc >= (i + 2)) && (argv[i+1][0] != '-'))
            {
                theta2 = atof(argv[++i]);
            }
        }
        else
        {
            cout << "ARGUMENT ERROR" << endl;
            printHelp();
            return 1;
        }
    }
    // Check for argument errors
    if(kVal > 128 || kVal < 1 || seqLen < kVal || numThreads < 1 || theta1 <= 0 || theta2 <= 0 || theta1 > 1 || theta2 > 1 || inptFile == NULL || outptFile == NULL || inptFile == "" || outptFile == "")
    {
        cout << "ARGUMENT ERROR" << endl;
        printHelp();
        return 1;
    }

    maxNum = ((kVal-1) / 32);

    popMask = (2.0)*((pow((long double)4 , (long double)(min(kVal , 32))) - 1)/3.0); // Keep odd bits
    popMask2 = popMask >> 1; // Keep even bits

    // Parse FASTA file to get sequence
    char *charSeq = (char *)malloc(seqLen + 1);
    unsigned int retrievedLen = getSequence(inptFile, seqLen, charSeq);
    //unsigned int retrievedLen = getSeq(charSeq , inptFile , seqLen);
    if(retrievedLen < kVal)
    {
        cout << "INPUT FILE ERROR" << endl;
        return 1;
    }

    // 2-bit encoding
    /*char* seq = (char *)calloc(retrievedLen , sizeof(char));
    // Store as array of integers, each int is one encoded character
    for (unsigned int i=0; i<retrievedLen; i++)
    {
        seq[i] = seq_nt4_table[(uint8_t)charSeq[i]];
    }*/

    // Tracks how many pairs had a Hamming distance of i, where i is an index of the array
    uint64_t *dists = (uint64_t *)calloc(kVal+1 , sizeof(uint64_t));

    // Run correct method
    regularVer(kVal , retrievedLen , charSeq , dists);
    output(dists , kVal , outptFile);

    free(dists);
    //free(seq);
    free(charSeq);

    return 0;
}