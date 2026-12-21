 struct Extra {uint32_t group,next;};
 static constexpr auto absent=UINT32_MAX;
 struct Plan {uint32_t first_group,extra;unsigned allele;};
 struct Entry {uint32_t tag=0,id=absent;};
