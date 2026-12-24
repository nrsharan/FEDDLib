#ifndef MATRIXENTRYPOSITIONS_hpp
#define MATRIXENTRYPOSITIONS_hpp

#include <vector>
#include <Tpetra_CrsMatrix.hpp>

/*!
 @brief Adds a sparse matrix to another one that has all of its entries, without searching for them every time

 update() finds where the entries of a source matrix are in the value array of a target matrix, with the source's
 global row and column numbers shifted (a block of a merged matrix). The positions are kept for as long as both
 matrices keep their graphs. Both matrices must be fill complete.
 */
namespace FEDD {

template <class SC, class LO, class GO, class NO>
class MatrixEntryPositions {
public:
    typedef Tpetra::CrsMatrix<SC,LO,GO,NO> TpetraMatrix_Type;
    typedef Tpetra::CrsGraph<LO,GO,NO> TpetraGraph_Type;

    /// @return false if the target lacks a row or an entry of the source on this process
    bool update(const TpetraMatrix_Type& source, const TpetraMatrix_Type& target, GO rowOffset = 0, GO colOffset = 0){
        if (!sourceGraph_.is_null() && sourceGraph_.getRawPtr() == source.getCrsGraph().getRawPtr() && targetGraph_.getRawPtr() == target.getCrsGraph().getRawPtr())
            return true;
        sourceGraph_ = Teuchos::null;
        const LO invalid = Teuchos::OrdinalTraits<LO>::invalid();
        auto sourceRowMap = source.getRowMap();
        auto sourceColMap = source.getColMap();
        auto targetRowMap = target.getRowMap();
        auto targetColMap = target.getColMap();
        // the target's local number of every column of the source
        std::vector<LO> column(sourceColMap->getLocalNumElements());
        for (size_t j=0; j<column.size(); j++)
            column[j] = targetColMap->getLocalElement( sourceColMap->getGlobalElement(j) + colOffset );

        auto sourceRows = source.getLocalRowPtrsHost();
        auto sourceIndices = source.getLocalIndicesHost();
        auto targetRows = target.getLocalRowPtrsHost();
        auto targetIndices = target.getLocalIndicesHost();
        std::vector<size_t> positionInRow(targetColMap->getLocalNumElements(), 0); // 1 + position, 0: not in this row
        positions_.resize(sourceIndices.extent(0));
        for (size_t i=0; i<sourceRowMap->getLocalNumElements(); i++) {
            if (sourceRows(i) == sourceRows(i+1))
                continue;
            LO row = targetRowMap->getLocalElement( sourceRowMap->getGlobalElement(i) + rowOffset );
            if (row == invalid)
                return false;
            for (size_t k=targetRows(row); k<targetRows(row+1); k++)
                positionInRow[targetIndices(k)] = k + 1;
            bool found = true;
            for (size_t k=sourceRows(i); k<sourceRows(i+1) && found; k++) {
                LO j = column[sourceIndices(k)];
                found = j != invalid && positionInRow[j] > 0;
                if (found)
                    positions_[k] = positionInRow[j] - 1;
            }
            for (size_t k=targetRows(row); k<targetRows(row+1); k++)
                positionInRow[targetIndices(k)] = 0;
            if (!found)
                return false;
        }
        sourceGraph_ = source.getCrsGraph();
        targetGraph_ = target.getCrsGraph();
        return true;
    }

    /// target += alpha * source, after update() with the same matrices returned true
    void add(SC alpha, const TpetraMatrix_Type& source, TpetraMatrix_Type& target) const{
        auto sourceValues = source.getLocalValuesHost(Tpetra::Access::ReadOnly);
        auto targetValues = target.getLocalValuesHost(Tpetra::Access::ReadWrite);
        for (size_t k=0; k<positions_.size(); k++)
            targetValues(positions_[k]) += alpha * sourceValues(k);
    }

private:
    std::vector<size_t> positions_; // of the source's entries, in the target's values
    Teuchos::RCP<const TpetraGraph_Type> sourceGraph_; // the graphs the positions belong to (kept, so that a new
    Teuchos::RCP<const TpetraGraph_Type> targetGraph_; // graph cannot have the same address)
};

}
#endif
