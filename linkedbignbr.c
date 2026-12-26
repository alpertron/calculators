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

#ifdef MALLOC_FOR_LINKED_BIGINT
#include <stdlib.h>
#endif
#include <string.h>
#include "bignbr.h"
#include "expression.h"
#include "linkedbignbr.h"
#ifdef FACTORIZATION_APP
#include "factor.h"
#endif

extern struct linkedBigInt *exprStack[EXPR_STACK_SIZE];
struct linkedBigInt astLinkedBigInt[NBR_LINKED_NODES];
struct linkedBigInt* pstFirstFree;
bool initLinkedBigIntDone = false;

bool initLinkedBigInt(void)
{
  if (initLinkedBigIntDone)
  {            // Linked list already init. Go out.
    return false;
  }
  initLinkedBigIntDone = true;
#ifndef MALLOC_FOR_LINKED_BIGINT
  struct linkedBigInt* pstLinkedBigInt = astLinkedBigInt;
  pstFirstFree = &astLinkedBigInt[0];
  for (int ctr = 0; ctr < (NBR_LINKED_NODES - 1); ctr++)
  {
    pstLinkedBigInt->pstNext = pstLinkedBigInt + 1;
    pstLinkedBigInt++;
  }
  pstLinkedBigInt->pstNext = NULL;
#endif
  memset(exprStack, 0, sizeof(exprStack));
  return true;
}

void getBigIntegerFromLinked(const struct linkedBigInt* pstLinkedBigInt, BigInteger* pBigInt)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  const limb* ptrLimbs = (const limb*)pstLinkedBigInt;
  pBigInt->nbrLimbs = ptrLimbs->x;
  pBigInt->sign = (ptrLimbs+1)->x;
  memcpy(pBigInt->limbs, ptrLimbs+2, pBigInt->nbrLimbs * sizeof(limb));
#else
  int lenBytes;
  const struct linkedBigInt* pstCurrentBigInt;
  limb* pLimb = &pBigInt->limbs[LIMBS_PER_LINKED_NODE-2];
  pBigInt->nbrLimbs = pstLinkedBigInt->node[0];
  pBigInt->sign = pstLinkedBigInt->node[1];
  lenBytes = (LIMBS_PER_LINKED_NODE - 2) * (int)sizeof(int);
  (void)memcpy(pBigInt->limbs, &pstLinkedBigInt->node[2], lenBytes);
  pstCurrentBigInt = pstLinkedBigInt;
  while (pstCurrentBigInt->pstNext != NULL)
  {
    pstCurrentBigInt = pstCurrentBigInt->pstNext;
    lenBytes = LIMBS_PER_LINKED_NODE * (int)sizeof(int);
    (void)memcpy(pLimb, &pstCurrentBigInt->node, lenBytes);
    pLimb += LIMBS_PER_LINKED_NODE;
  }
#endif
}

void deleteLinkedBigInteger(struct linkedBigInt* pstLinkedBigInt)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  free(pstLinkedBigInt);
#else
  if (pstLinkedBigInt != NULL)
  {    // Send this linked big number to linked free area.
    struct linkedBigInt* pstOldFirstFree = pstFirstFree;
    struct linkedBigInt* pstDeletedBigInt = pstLinkedBigInt;
    pstFirstFree = pstLinkedBigInt;
    while (pstDeletedBigInt->pstNext != NULL)
    {   // Loop to find last element of linked big number.
      pstDeletedBigInt = pstDeletedBigInt->pstNext;
    }
    // Make the old linked big number to be the first part of linked free area.
    pstDeletedBigInt->pstNext = pstOldFirstFree;
  }
#endif
}

static void setLinkedElement(struct linkedBigInt** ppstLinkedBigInt, int nbrLimbs,
  enum eSign sign, const limb* pLimbs)
{
  int lenBytes;
#ifdef MALLOC_FOR_LINKED_BIGINT
  limb* ptrLimb;
  if (*ppstLinkedBigInt != NULL)
  {
    free(*ppstLinkedBigInt);
  }
  lenBytes = nbrLimbs * (int)sizeof(limb);
  *ppstLinkedBigInt = (struct linkedBigInt*)malloc(lenBytes + 2 * sizeof(limb));
  ptrLimb = (limb*)*ppstLinkedBigInt;
  ptrLimb->x = nbrLimbs;
  (ptrLimb+1)->x = sign;
  (void)memcpy(ptrLimb + 2, pLimbs, lenBytes);
#else
  int ctrLimbs;
  struct linkedBigInt* pstLinkedBigInt = *ppstLinkedBigInt;
  deleteLinkedBigInteger(pstLinkedBigInt); // Delete old number.
  *ppstLinkedBigInt = pstFirstFree;
  pstFirstFree->node[0] = nbrLimbs;
  pstFirstFree->node[1] = sign;
  lenBytes = (LIMBS_PER_LINKED_NODE - 2) * (int)sizeof(int);
  (void)memcpy(&pstFirstFree->node[2], pLimbs, lenBytes);
  ctrLimbs = LIMBS_PER_LINKED_NODE - 2;
  while (ctrLimbs < nbrLimbs)
  {
    pstFirstFree = pstFirstFree->pstNext;
    lenBytes = LIMBS_PER_LINKED_NODE * (int)sizeof(int);
    (void)memcpy(&pstFirstFree->node, &pLimbs[ctrLimbs], lenBytes);
    ctrLimbs += LIMBS_PER_LINKED_NODE;
  }
  pstLinkedBigInt = pstFirstFree->pstNext;
  pstFirstFree->pstNext = NULL;    // End of link of big number.
  pstFirstFree = pstLinkedBigInt;  // First link of first area.
#endif
}

void setLinkedChars(struct linkedBigInt** ppstLinkedBigInt, int nbrLimbs, const char* pChars)
{
  int lenBytes;
#ifdef MALLOC_FOR_LINKED_BIGINT
  limb* ptrLimb;
  if (*ppstLinkedBigInt != NULL)
  {
    free(*ppstLinkedBigInt);
  }
  lenBytes = nbrLimbs * (int)sizeof(limb);
  *ppstLinkedBigInt = (struct linkedBigInt*)malloc(lenBytes + 2*sizeof(limb));
  ptrLimb = (limb*)*ppstLinkedBigInt;
  ptrLimb->x = nbrLimbs;
  (ptrLimb+1)->x = SIGN_POSITIVE;
  (void)memcpy(ptrLimb + 2, pChars, lenBytes);
#else
int ctrChars;
struct linkedBigInt* pstLinkedBigInt = *ppstLinkedBigInt;
deleteLinkedBigInteger(pstLinkedBigInt); // Delete old number.
*ppstLinkedBigInt = pstFirstFree;
pstFirstFree->node[0] = nbrLimbs;
pstFirstFree->node[1] = SIGN_POSITIVE;
lenBytes = (LIMBS_PER_LINKED_NODE - 2) * (int)sizeof(int);
(void)memcpy(&pstFirstFree->node[2], pChars, lenBytes);
ctrChars = (LIMBS_PER_LINKED_NODE - 2) * sizeof(limb);
while (ctrChars < nbrLimbs * sizeof(limb))
{
  pstFirstFree = pstFirstFree->pstNext;
  lenBytes = LIMBS_PER_LINKED_NODE * (int)sizeof(int);
  (void)memcpy(&pstFirstFree->node, pChars + ctrChars, lenBytes);
  ctrChars += LIMBS_PER_LINKED_NODE * sizeof(limb);
}
pstLinkedBigInt = pstFirstFree->pstNext;
pstFirstFree->pstNext = NULL;    // End of link of big number.
pstFirstFree = pstLinkedBigInt;  // First link of first area.
#endif
}

void setLinkedBigInteger(struct linkedBigInt** ppstLinkedBigInt, const BigInteger* pBigInt)
{
  setLinkedElement(ppstLinkedBigInt, pBigInt->nbrLimbs, pBigInt->sign, pBigInt->limbs);
}

void setLinkedLimbs(struct linkedBigInt** ppstLinkedBigInt, const limb* pLimbs)
{
  setLinkedElement(ppstLinkedBigInt, NumberLength, SIGN_POSITIVE, pLimbs + 1);
}

bool linkedBigIntIsZero(const struct linkedBigInt* pstLinkedBigInt)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  const limb* ptrLimb = (const limb*)pstLinkedBigInt;
  if ((ptrLimb->x == 1) && (ptrLimb + 2)->x == 0)
#else
  if ((pstLinkedBigInt->node[0] == 1) && (pstLinkedBigInt->node[2] == 0))
#endif
  {
    return true;    // Number is zero.
  }
  return false;     // Number is not zero.
}

bool linkedBigIntIsOne(const struct linkedBigInt* pstLinkedBigInt)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  const limb* ptrLimb = (const limb*)pstLinkedBigInt;
  if ((ptrLimb->x == 1) && ((ptrLimb + 1)->x == SIGN_POSITIVE) && ((ptrLimb + 2)->x == 1))
#else
  if ((pstLinkedBigInt->node[0] == 1) && (pstLinkedBigInt->node[2] == 1) &&
    ((enum eSign)pstLinkedBigInt->node[1] == SIGN_POSITIVE))
#endif
  {
    return true;    // Number is one.
  }
  return false;     // Number is not one.
}

bool linkedBigIntIsIntValue(const struct linkedBigInt* pstLinkedBigInt, int value)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  const limb* ptrLimb = (const limb*)pstLinkedBigInt;
  if ((ptrLimb->x == 1) &&
    ((ptrLimb + 2)->x == (value >= 0 ? value : -value)) &&
    ((ptrLimb + 1)->x == (value >= 0 ? SIGN_POSITIVE : SIGN_NEGATIVE)))
#else
  if ((pstLinkedBigInt->node[0] == 1) &&
    (pstLinkedBigInt->node[2] == (value >= 0 ? value : -value)) &&
    ((enum eSign)pstLinkedBigInt->node[1] == (value >= 0 ? SIGN_POSITIVE : SIGN_NEGATIVE)))
#endif
  {
    return true;    // Number is one.
  }
  return false;     // Number is not one.
}

bool linkedBigIntIsMinusOne(const struct linkedBigInt* pstLinkedBigInt)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  const limb* ptrLimb = (const limb*)pstLinkedBigInt;
  if ((ptrLimb->x == 1) && ((ptrLimb + 1)->x == SIGN_NEGATIVE) && ((ptrLimb + 2)->x == 1))
#else
  if ((pstLinkedBigInt->node[0] == 1) && (pstLinkedBigInt->node[2] == 1) &&
    ((enum eSign)pstLinkedBigInt->node[1] == SIGN_NEGATIVE))
#endif
  {
    return true;    // Number is minus one.
  }
  return false;     // Number is not minus one.
}

void linkedBigIntChSign(struct linkedBigInt* pstLinkedBigInt)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  limb* ptrLimb = (limb*)pstLinkedBigInt;
  if ((ptrLimb->x == 1) && ((ptrLimb + 2)->x == 0))
  {    // Value is zero. Do not change sign.
    return;
  }
  if ((ptrLimb + 1)->x == SIGN_POSITIVE)
  {
    (ptrLimb + 1)->x = SIGN_NEGATIVE;
  }
  else
  {
    (ptrLimb + 1)->x = SIGN_POSITIVE;
  }
#else
  if ((pstLinkedBigInt->node[0] == 1) && (pstLinkedBigInt->node[2] == 0))
  {    // Value is zero. Do not change sign.
    return;
  }
  if ((enum eSign)pstLinkedBigInt->node[1] == SIGN_POSITIVE)
  {
    pstLinkedBigInt->node[1] = SIGN_NEGATIVE;
  }
  else
  {
    pstLinkedBigInt->node[1] = SIGN_POSITIVE;
  }
#endif
}

void intToLinkedBigInt(struct linkedBigInt** ppstLinkedBigInt, int value)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  limb* ptrLimb;
  if (*ppstLinkedBigInt != NULL)
  {
    free(*ppstLinkedBigInt);
  }
  int nbrLimbs = 1;
  int lenBytes = nbrLimbs * (int)sizeof(limb);
  *ppstLinkedBigInt = (struct linkedBigInt*)malloc(lenBytes + 2 * sizeof(limb));
  ptrLimb = (limb*)*ppstLinkedBigInt;
  ptrLimb->x = nbrLimbs;
  if (value >= 0)
  {
    (ptrLimb + 2)->x = value;
    (ptrLimb + 1)->x = SIGN_POSITIVE;
  }
  else
  {
    (ptrLimb + 2)->x = -value;
    (ptrLimb + 1)->x = SIGN_NEGATIVE;
  }
#else
  int* pNode;
  struct linkedBigInt* pstLinkedBigInt = *ppstLinkedBigInt;
  deleteLinkedBigInteger(pstLinkedBigInt);  // Delete old number.
  pNode = pstFirstFree->node;
  *ppstLinkedBigInt = pstFirstFree;
  if (value >= 0)
  {
    *(pNode+2) = value;
    *(pNode+1) = SIGN_POSITIVE;
  }
  else
  {
    *(pNode+2) = -value;
    *(pNode+1) = SIGN_NEGATIVE;
  }
  *pNode = 1;    // Number of limbs.
  pstLinkedBigInt = pstFirstFree->pstNext;
  pstFirstFree->pstNext = NULL;    // End of link of big number.
  pstFirstFree = pstLinkedBigInt;  // First link of first area.
#endif
}

int compareLinkedBigInts(const struct linkedBigInt* pstFirstLinkedBigInt,
                         const struct linkedBigInt* pstSecondLinkedBigInt)
{
  bool equal = false;
#ifdef MALLOC_FOR_LINKED_BIGINT
  const limb *ptrLimbs1 = (const limb*)pstFirstLinkedBigInt;
  const limb *ptrLimbs2 = (const limb*)pstSecondLinkedBigInt;
  int sign1 = (ptrLimbs1 + 1)->x;
  int sign2 = (ptrLimbs2 + 1)->x;
  if ((sign1 == SIGN_POSITIVE) && (sign2 == SIGN_NEGATIVE))
  {
    return 1;    // First number is greater than second number.
  }
  if ((sign1 == SIGN_NEGATIVE) && (sign2 == SIGN_POSITIVE))
  {
    return -1;   // First number is less than second number.
  }
  int borrow = 0;
  if (ptrLimbs1->x != ptrLimbs2->x)
  {    // The number of limbs are different.
    if (ptrLimbs1->x < ptrLimbs2->x)
    {
      borrow = -1;   // Absolute value of first number is less than second number.
    }
  }
  else
  {
    // The number of limbs are equal.
    // Subtract first number minus second number and check the sign of result.
    int nbrLimbs = ptrLimbs1->x;
    ptrLimbs1 += 2;    // Point to limbs of big number.
    ptrLimbs2 += 2;
    equal = true;
    for (int limbNbr = 0; limbNbr < nbrLimbs; limbNbr++)
    {
      if (equal && (ptrLimbs1->x != ptrLimbs2->x))
      {
        equal = false;
      }
      borrow = (borrow + ptrLimbs1->x - ptrLimbs2->x) >> BITS_PER_GROUP;
      ptrLimbs1++;
      ptrLimbs2++;
    }
  }
#else
  const struct linkedBigInt* pstLinkedBigInt1 = pstFirstLinkedBigInt;
  const struct linkedBigInt* pstLinkedBigInt2 = pstSecondLinkedBigInt;
  const int* pNode1 = pstLinkedBigInt1->node;
  const int* pNode2 = pstLinkedBigInt2->node;
  int sign1 = *(pNode1 + 1);
  int sign2 = *(pNode2 + 1);
  if ((sign1 == SIGN_POSITIVE) && (sign2 == SIGN_NEGATIVE))
  {
    return 1;    // First number is greater than second number.
  }
  if ((sign1 == SIGN_NEGATIVE) && (sign2 == SIGN_POSITIVE))
  {
    return -1;   // First number is less than second number.
  }
  int borrow = 0;
  if (*pNode1 != *pNode2)
  {    // The number of limbs are different.
    if (*pNode1 < *pNode2)
    {
      borrow = -1;   // Absolute value of first number is less than second number.
    }
  }
  else
  {
    // The number of limbs are equal.
    // Subtract first number minus second number and check the sign of result.
    int nbrLimbs = *pNode1;
    int nodeIndex = 2;
    equal = true;
    for (int limbNbr = 0; limbNbr < nbrLimbs; limbNbr++)
    {
      if (equal && (*(pNode1 + nodeIndex) != *(pNode2 + nodeIndex)))
      {
        equal = false;
      }
      borrow = (borrow + *(pNode1 + nodeIndex) - *(pNode2 + nodeIndex)) >> BITS_PER_GROUP;
      nodeIndex++;
      if (nodeIndex == LIMBS_PER_LINKED_NODE)
      {
        pstLinkedBigInt1 = pstLinkedBigInt1->pstNext;
        pstLinkedBigInt2 = pstLinkedBigInt2->pstNext;
        pNode1 = pstLinkedBigInt1->node;
        pNode2 = pstLinkedBigInt2->node;
        nodeIndex = 0;
      }
    }
  }
#endif
  if (equal)
  {
    return 0;  // Numbers are equal.
  }
  if (sign1 == SIGN_POSITIVE)
  {
    return (borrow == 0) ? 1 : -1;   // First number is greater than second number.
  }
  return (borrow == 0) ? -1 : 1;     // First number is less than second number.
}

int compareLinkedBigToIntValue(const struct linkedBigInt* pstLinkedBigInt, int value)
{
#ifdef MALLOC_FOR_LINKED_BIGINT
  const limb* ptrLimbs = (const limb*)pstLinkedBigInt;
  if (ptrLimbs->x > 1)
  {
    return 1;  // Linked big integer is greater than the integer value.
  }
  int linkedValue = (ptrLimbs + 2)->x;
#else
  const int* pNode = pstLinkedBigInt->node;
  if (*pNode > 1)
  {
    return 1;  // Linked big integer is greater than the integer value.
  }
  int linkedValue = *(pNode + 2);
#endif
  if (linkedValue > value)
  {
    return 1;  // Linked big integer is greater than the integer value.
  }
  if (linkedValue < value)
  {
    return -1; // Linked big integer is less than the integer value.
  }
  return 0;    // Linked big integer is equal to the integer value.
}