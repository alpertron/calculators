//
// This file is part of Alpertron Calculators.
//
// Copyright 2021 Dario Alejandro Alpern
//
// Alpertron Calculators is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// Alpertron Calculators is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with Alpertron Calculators.  If not, see <http://www.gnu.org/licenses/>.
//
#ifndef LINKED_BIGNBR_H
#define LINKED_BIGNBR_H

#define NBR_LINKED_NODES      3000000
#define LIMBS_PER_LINKED_NODE       7  // It must be greater than 2.

struct linkedBigInt
{
  struct linkedBigInt* pstNext;
  int node[LIMBS_PER_LINKED_NODE];
};

bool initLinkedBigInt(void);
void getBigIntegerFromLinked(const struct linkedBigInt* pstLinkedBigInt, BigInteger* pBigInt);
void setLinkedLimbs(struct linkedBigInt** ppstLinkedBigInt, const limb* pLimbs);
void setLinkedChars(struct linkedBigInt** ppstLinkedBigInt, int nbrLimbs, const char* pChars);
void setLinkedBigInteger(struct linkedBigInt** pstLinkedBigInt, const BigInteger* pBigInt);
void deleteLinkedBigInteger(struct linkedBigInt* pstLinkedBigInt);
bool linkedBigIntIsZero(const struct linkedBigInt* pstLinkedBigInt);
bool linkedBigIntIsOne(const struct linkedBigInt* pstLinkedBigInt);
bool linkedBigIntIsMinusOne(const struct linkedBigInt* pstLinkedBigInt);
bool linkedBigIntIsIntValue(const struct linkedBigInt* pstLinkedBigInt, int value);
void linkedBigIntChSign(struct linkedBigInt* pstLinkedBigInt);
void intToLinkedBigInt(struct linkedBigInt** ppstLinkedBigInt, int value);
int compareLinkedBigInts(const struct linkedBigInt* pstFirstLinkedBigInt,
  const struct linkedBigInt* pstSecondLinkedBigInt);
int compareLinkedBigToIntValue(const struct linkedBigInt* pstLinkedBigInt, int value);


#endif